from glycolysis.pars import load_params

params = load_params('glycolysis/pars.yml')

def mm_sat(x:float, km:float)->float:
    # saturation part of michaelis-menten eq.
    # returns value between 1 (km<<1) and close to 0 (km >>1)
    return x / (km + x)

def hill_inhib(x, ki, n=1):
    return 1.0 / (1.0 + (x / ki)**n)

def inhib_pH(ph, pH_half=6.9, hill=2.0):
    """PFK inhibition by acidosis using pH directly."""
    return 1.0 / (1.0 + 10**(hill * (pH_half - ph)))

def ensure_pos(x):
    return max(x, 0.0)

# def unpack_y(y):
#     N_glut_mem, g_in, g6p, f16bp, atp, acid = y

def est_ph(acid):
    # acid load; clamp pH to keep in sane range
    ph = params.acid.ph_rest - params.acid.beta_ph * acid
    return max(params.acid.ph_min, min(params.acid.ph_max, ph))


def n_glut4_dt(t, N_glut_mem, demand_signal_t):
    '''calculate membran located glut4 transporter (in/decrease based on exercise signal)
     value is expressed as fraction (relative to total,training status dependent)'''

    p = params.transport
    k_insert = demand_signal_t * p.k_insert * (p.N_glut_total - N_glut_mem)
    k_internalise = N_glut_mem * p.k_internalise
    return k_insert - k_internalise