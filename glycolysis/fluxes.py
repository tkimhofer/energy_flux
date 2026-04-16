from glycolysis.helpers import mm_sat, inhib_pH, hill_inhib
from glycolysis.pars import load_params

params = load_params('glycolysis/pars.yml')

def v_glut4(N_glut, params):
    """Glucose flux from blood to muscle (MM)
    N_glut represents the amount of glut4 transporter located on tissue cell membranes
    N_glut is assigned dynamically based on atp requirement
    """

    p = params.transport
    return p.vmax_in * N_glut * p.g_ext / (p.km_in + p.g_ext)

def v_hk_like(g_in, atp, g6p, vmax, km_g, km_atp, ki_g6p, n=2):
    """Hexokinase flux (glucose trapping)"""

    # substrates
    sat_gluc = mm_sat(g_in, km_g)
    sat_atp = mm_sat(atp, km_atp)

    # regulation
    inhib_g6p = hill_inhib(g6p, ki_g6p, n)

    return vmax * sat_gluc * sat_atp * inhib_g6p

def v_pfk1_like(
    hexose_pool: float, atp: float, amp: float, ph: float, citrate: float,
    vmax: float, km_f6p: float, km_atp: float,
    ki_atp: float, ka_amp: float, pH_half: float, ki_citrate: float,
    hill_pH: float=2.0
):
    """PFK1-like flux using hexose phosphate pool (G6P + F6P).
    PPP not considered here as modelling in muscle during exercise (draw f26bp ~ 0)
    """

    # substrates
    sat_hexose_pool = mm_sat(hexose_pool, km_f6p)
    sat_atp = mm_sat(atp, km_atp)

    # allosteric regulation
    act_amp = mm_sat(amp, ka_amp)  # activation
    inhib_atp = hill_inhib(atp, ki_atp, n=1)
    inhib_ph = inhib_pH(ph, pH_half=pH_half, hill=hill_pH)
    inhib_citrate = hill_inhib(citrate, ki_citrate, n=1)
    # f26bp inhib not included as PPP draw likely negligible under hiit conditions

    out = vmax * sat_hexose_pool * sat_atp * act_amp * inhib_atp * inhib_ph * inhib_citrate

    # print(
    #     f"hexose_pool={hexose_pool:.4f}, atp={atp:.4f}, amp={amp:.4f}, ph={ph:.4f}, citrate={citrate:.4f}, "
    #     # f"sub_f6p={sub_f6p:.6f}, sub_atp={sub_atp:.6f}, "
    #     f"act_amp={act_amp:.6f}, inhib_atp={inhib_atp:.6f}, "
    #     f"inhib_citrate={inhib_citrate:.6f}, ph_factor={inhib_ph:.6f}, "
    #     f"vmax={vmax:.4f}, v_pfk={out:.4f}"
    # )
    # print("\n")

    return out #vmax * sat_hexose_pool * sat_atp * act_amp * inhib_atp * inhib_ph * inhib_citrate


def v_gapdh(triose: float, nad: float,
            vmax: float, km_triose: float, km_nad: float) -> float:
    """GAPDH: triose → 1,3-BPG, produces NADH"""

    sat_triose = mm_sat(triose, km_triose)
    sat_nad = mm_sat(nad, km_nad)

    return vmax * sat_triose * sat_nad

def v_pk_like(aldol_pool, atp, f16bp, v_max, km_pep, ka_f16bp, ki_atp): #alanine, ka_alanine
    '''pyruvate kinase -like activity
    lumping from aldolase to enolase
    atp consumption not included as net bill considered upstream
    adp and anorganic phosphate (substrates) not included here as assumed to be present in sufficient quantities
    '''
    # substrates
    sat_aldol_pool = mm_sat(aldol_pool, km_pep)
    # sat_adp = mm_sat(adp, km_adp)

    # regulation
    act_f16bp = mm_sat(f16bp, ka_f16bp)  # activation
    inhib_atp = hill_inhib(atp, ki_atp, n=1)

    return v_max * sat_aldol_pool * act_f16bp * inhib_atp



def v_ldh_like(pyruvate, nadh, lactate, nad, vmax_f, vmax_r, km_pyruvate, km_nadh, km_nad, km_lactate):
    """Reversible simplified LDH flux.

    Forward:  pyruvate + NADH -> lactate + NAD+
    Reverse:  lactate + NAD+ -> pyruvate + NADH
    """

    # lfh
    sat_pyruvate = mm_sat(pyruvate, km_pyruvate)
    sat_nadh = mm_sat(nadh, km_nadh)

    # rhs
    sat_lactate = mm_sat(lactate, km_lactate)
    sat_nad = mm_sat(nad, km_nad)

    return (vmax_f * sat_pyruvate * sat_nadh) - (vmax_r * sat_lactate * sat_nad)



def v_lactate_export(lac_in, vmax_export, km_export):
    sat_lac_in = mm_sat(lac_in, km_export)
    return max(0., vmax_export * sat_lac_in)

def v_lactate_export_linear(lac_in, lac_blood, k_export):
    return max(0.0, k_export * (lac_in - lac_blood))