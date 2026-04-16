import yaml
from dataclasses import dataclass

@dataclass
class TransportParams:
    vmax_in: float
    km_in: float
    g_ext: float
    k_insert: float
    k_internalise: float
    N_glut_total: float

@dataclass
class HKParams:
    vmax_hk: float
    km_hk: float
    km_atp: float
    ki_g6p: float
    hill_g6p: float

@dataclass
class PFKParams:
    vmax: float
    km: float
    km_atp: float
    ki_atp: float
    ka_amp: float
    ki_citrate: float
    pH_half: float
    hill_pH: float

@dataclass
class GPDHParams:
    vmax: float
    km_triose: float
    km_nad: float

@dataclass
class PKParams:
    vmax: float
    km: float
    ka_f16bp: float
    ki_atp: float

@dataclass
class LDHParams:
    vmax_f: float
    vmax_r: float
    km_pyr: float
    km_nadh: float
    km_lactate: float
    km_nad: float

@dataclass
class LacParams:
  vmax: float
  km: float
  k_lin: float
  blood_rest: float

@dataclass
class RedoxParams:
    NAD_total: float
    vmax_ox: float
    km_ox: float

@dataclass
class EnergyParams:
    A_total: float
    yield_atp_gly: float
    k_atp_demand_base: float
    k_atp_demand_ex: float

@dataclass
class AcidParams:
    ph_rest: float
    beta_ph: float
    ph_min: float
    ph_max: float
    alpha_gly: float
    alpha_atp: float
    # alpha_demand: float
    k_acid_clear: float

@dataclass
class SignalParams:
    demand_baseline: float
    demand_amp: float
    demand_t_on: float
    demand_t_off: float

@dataclass
class ModelParams:
    transport: TransportParams
    hk: HKParams
    pfk: PFKParams
    gpdh: GPDHParams
    pk: PKParams
    ldh: LDHParams
    lactate_export: LacParams
    redox: RedoxParams
    energy: EnergyParams
    acid: AcidParams
    signal: SignalParams
    citrate_rest: float
    tca_pyr: float
    ksink: float


def load_params(path: str) -> ModelParams:
    with open(path, "r") as f:
        d = yaml.safe_load(f)

    return ModelParams(
        transport=TransportParams(**d["glucose_import"]),
        hk=HKParams(**d["hk"]),
        pfk=PFKParams(**d["pfk1"]),
        gpdh = GPDHParams(**d["gpdh"]),
        pk=PKParams(**d["pk"]),
        ldh=LDHParams(**d["ldh"]),
        lactate_export=LacParams(**d["lactate_export"]),
        redox=RedoxParams(**d["redox"]),
        energy=EnergyParams(**d["energy"]),
        acid=AcidParams(**d["acid"]),
        signal=SignalParams(**d["signal"]),
        citrate_rest=d["citrate_rest"],
        tca_pyr = d["tca_pyr"],
        ksink=d["k_sink"]
        # A_total=d["A_total"],
    )

# params = load_params('pars.yml')