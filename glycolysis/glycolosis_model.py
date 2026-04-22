from glycolysis.pars import ModelParams, load_params
from glycolysis.helpers import est_ph, n_glut4_dt, mm_sat
from glycolysis.fluxes import v_glut4, v_hk_like, v_pfk1_like, v_pk_like, v_ldh_like, v_lactate_export_linear, v_gapdh
params = load_params('glycolysis/pars.yml')

class GlycolysisModel:
    def __init__(self, params: ModelParams):
        self.params = params

    def energy_demand_signal(self, t: float) -> float:
        '''create signal (u) corresponding to atp demand,
        conceptually this signal is not in absolute atp units but relative to  atp demand at rest
        ("dimensionless workload index")
        the signal is used downstream to ...
            i. trigger glut4 transporter capacity (ie, incr. glucose transport from blood into muscle)
            ii. define net atp demand with consumption and exercise demand ("*_ex" in formula below):
                v_atp_demand = (v_hk + v_pfk) + params.energy.k_atp_demand_ex * max(0., u - 1.)
                u scales k_atp_demand_ex, whereas min(u) = 1 -> k_atp_demand_ex will be zero
                k_atp_demand_ex (=2) is atp consumption rate
        '''
        p = self.params.signal
        return p.demand_amp if p.demand_t_on <= t < p.demand_t_off else p.demand_baseline

    def rhs(self, t, y):
        '''defining integration routine for single time point'''
        N_glut_mem, g_in, g6p, f16bp, atp, acid, triose_pool, pep, pyruvate, nadh, lactate = y

        N_glut_mem = max(N_glut_mem, 0.0)
        g_in = max(g_in, 0.0)
        g6p = max(g6p, 0.0)
        f16bp = max(f16bp, 0.0)
        atp = max(atp, 0.0)
        acid = max(acid, 0.0)
        triose_pool = max(triose_pool, 0.0)
        pep = max(pep, 0.0)
        pyruvate = max(pyruvate, 0.0)
        nadh = max(nadh, 0.0)
        lactate = max(lactate, 0.0)

        u = self.energy_demand_signal(t)

        # adenylate mp+dp pool: using amp as coarse surrogate for adp+amp
        aden_pool_non_atp = max(self.params.energy.A_total - atp, 0.05)

        # nad in cytosole (redox pool)
        nad = max(self.params.redox.NAD_total - nadh, 0.0)

        # ph based on acid load
        ph = est_ph(acid)

        ### GLU IMPORT & UPPER GLYCOLYSIS PART
        # GLUT4 dynamics and glucose transport
        dN_glut_mem_dt = n_glut4_dt(t, N_glut_mem, u)
        v_transp = v_glut4(N_glut_mem, params)

        # R1: glu + atp -> g6p + adp
        v_hk = v_hk_like(
            g_in=g_in,
            atp=atp,
            g6p=g6p,

            vmax=params.hk.vmax_hk,
            km_g=params.hk.km_hk,
            km_atp=params.hk.km_atp,

            ki_g6p=params.hk.ki_g6p,
            n=params.hk.hill_g6p
        )

        # R3: f6p + atp -> f16bp + adp

        v_pfk = v_pfk1_like(
            hexose_pool=g6p,
            atp=atp,
            amp=aden_pool_non_atp, ph=ph, citrate=params.citrate_rest,

            vmax=params.pfk.vmax,
            km_f6p=params.pfk.km,
            km_atp=params.pfk.km_atp,

            ka_amp=params.pfk.ka_amp,
            ki_atp=params.pfk.ki_atp,
            ki_citrate=params.pfk.ki_citrate,
            pH_half=params.pfk.pH_half,
            hill_pH=params.pfk.hill_pH
        )

        ### LOWER GLYCOLYSIS PART
        k_ald = 1. # aldolase / triosephosphat-isomerase
        v_ald = k_ald * f16bp # stoichiometry handled in mass balance below

        v_bpg = v_gapdh(
            triose=triose_pool,
            nad=nad,
            vmax=params.gpdh.vmax,
            km_triose=params.gpdh.km_triose,
            km_nad=params.gpdh.km_nad
        )
        v_nadh_prod = 1.0 * v_bpg

        v_pep = 1 * v_bpg
        v_atp_prod_pgk = v_pep


        # R9: pep + adp -> pyruvate + atp
        v_pk = v_pk_like(
            aldol_pool=pep,
            atp=atp,
            f16bp=f16bp,
            v_max=params.pk.vmax,
            km_pep=params.pk.km,
            ka_f16bp=params.pk.ka_f16bp,
            ki_atp=params.pk.ki_atp)

        v_atp_prod_pk = v_pk

        v_ldh = v_ldh_like(
            pyruvate=pyruvate,
            nadh=nadh,
            lactate=lactate,
            nad=nad,
            vmax_f=params.ldh.vmax_f,
            vmax_r=params.ldh.vmax_r,
            km_pyruvate=params.ldh.km_pyr,
            km_nadh=params.ldh.km_nadh,
            km_lactate=params.ldh.km_lactate,
            km_nad=params.ldh.km_nad,
        )

        v_lac = v_lactate_export_linear(
            lac_in=lactate,
            lac_blood=params.lactate_export.blood_rest,
            k_export=params.lactate_export.k_lin
        )

        # dummy sink for TCA cycle (not modelled yet)
        v_pyruvate_use = params.tca_pyr * pyruvate

        # atp demand and production
        v_gly = v_pk  ### flux that represents net glycolytic ATP production
        v_atp_prod = v_atp_prod_pgk + v_atp_prod_pk # v_gly * params.energy.yield_atp_gly
        # v_atp_demand = params.energy.k_atp_demand_base + params.energy.k_atp_demand_ex * (u - 1.0)
        # u = 1 -> at rest, so no exercise term added
        # u > 1 -> extra ATP consumption rate
        # iff u==2: add params.energy.k_atp_demand_ex
        # iff u==3: 2 * add params.energy.k_atp_demand_ex
        v_atp_demand = (v_hk + v_pfk) + params.energy.k_atp_demand_ex * max(0., u - 1.)

        # nadh oxidation (nad recycling)
        v_nadh_ox = params.redox.vmax_ox * mm_sat(nadh, params.redox.km_ox)

        # acid production and clearance
        acid_prod = params.acid.alpha_atp * v_atp_demand + params.acid.alpha_gly * v_gly
        acid_clear = params.acid.k_acid_clear * acid

        # state derivatives (mass balance)
        dG_pool_dt = v_transp - v_hk
        dG6P_dt = v_hk - v_pfk
        dF16BP_dt = v_pfk - v_ald
        dTriose_dt = 2.0 * v_ald - v_bpg
        dPEP_dt = v_pep - v_pk
        dPuruvate_dt = v_pk - v_ldh - v_pyruvate_use
        dATP_dt = v_atp_prod - v_atp_demand
        dAcid_dt = acid_prod - acid_clear
        dNADH_dt = v_nadh_prod - (v_ldh + v_nadh_ox)
        dLactate_dt = v_ldh - v_lac

        if atp <= 0.0 and dATP_dt < 0.0:
            dATP_dt = 0.0

        # print(f"pd: {ph}, dATP_dt: {dATP_dt}, v_atp_demand: {v_atp_demand}, v_atp_prod: {v_atp_prod}")
        # print(f"pd: {ph}, ")
        # print(
        #     f"t={t:.4f}, "
        #     f"atp={atp:.4f}, g6p={g6p:.4f}, f16bp={f16bp:.4f}, triose={triose_pool:.4f}, "
        #     f"pep={pep:.4f}, pyr={pyruvate:.4f}, nadh={nadh:.4f}, lac={lactate:.4f}, "
        #     f"v_pfk={v_pfk:.4f}, v_pk={v_pk:.4f}, v_ldh={v_ldh:.4f}"
        # )

        return [dN_glut_mem_dt, dG_pool_dt, dG6P_dt, dF16BP_dt, dATP_dt, dAcid_dt, dTriose_dt, dPEP_dt, dPuruvate_dt, dNADH_dt, dLactate_dt]