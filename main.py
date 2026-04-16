import numpy as np
import matplotlib.pyplot as plt
from importlib import reload
import copy

import glycolysis.glycolosis_model as gm
import glycolysis.simulate as sim
from glycolysis.glycolosis_model import params

reload(gm)
reload(sim)


conc_t0 = dict(
    n_glut4_mem = 0.1, # 10% of avail GLUT4 transporters located on membrane
    g_in = 0.2, # low intracellular glucose conc (mM)
    g6p = 0., # hexose-P pool (neg feedback hk) (mM)
    f16bp = 0., # last step investment phase (low at rest) (mM)
    atp = 3.0, # atp pool (heavily buffered in cell, physiological ~3–8 mM range) (mM)
    acid = 0., # no accumulated acid initially, build up later (pH inhibiting pfk)
    triose_pool = 0,
    pep = 0,
    pyruvate = 0., # ending glycolysis -> pass on to LDH / PFK (mito)
    nadh = 0., # low conc of reduced form of avail redox pool in cytosole
    lactate_in = 0 # intracellular lactate conc (zero initially), recycling nad
)

def check_y0(conc_t0: dict, params) -> bool:
    checks = {
        "n_glut4_mem_range": 0.0 <= conc_t0['n_glut4_mem'] <= 1.0,
        "g_in_nonneg": conc_t0['g_in'] >= 0.0,
        "g6p_nonneg": conc_t0['g6p'] >= 0.0,
        "f16bp_nonneg": conc_t0['f16bp'] >= 0.0,
        "triosepool_nonneg": conc_t0['triose_pool'] >= 0.0,
        "pep_nonneg": conc_t0['pep'] >= 0.0,
        "atp_pool": 0.0 <= conc_t0['atp'] <= params.energy.A_total,
        "acid_nonneg": conc_t0['acid'] >= 0.0,
        "pyruvate_nonneg": conc_t0['pyruvate'] >= 0.0,
        "nadh_pool": 0.0 <= conc_t0['nadh'] <= params.redox.NAD_total,
        "lactate_in_nonneg": conc_t0['lactate_in'] >= 0.0,
    }

    for name, ok in checks.items():
        if not ok:
            print(f"Invalid initial condition: {name}")

    return all(checks.values())
check_y0(conc_t0, params)



y0 = list(conc_t0.values())
labs = conc_t0.keys()

# labs = ['n_glut4_mem', 'g_in', 'g6p', 'f16bp', 'atp', 'acid', 'pyruvate', 'nadh', 'lactate_in']
# y0 = [0.1, 0.1, 0.1, 7]          # initial N_glut, G_in, G6P
nt=200
t_span = (0.0, nt)
t_eval = np.linspace(*t_span, int(nt))

model = gm.GlycolysisModel(gm.params)

# m1 = copy.deepcopy(model)
# m1.params.energy.yield_atp_gly = 2*1000 # conversion to mmol

sol = sim.simulate(model, y0, t_span, t_eval)

if not sol.success:
    raise Exception('fitting did not succeed')
else:
    f, axs = plt.subplots(4, 1, sharex=True)
    for i, x in enumerate(labs):
        if x in ['g6p', 'f16bp']: w = 1
        elif x in ['atp']: w = 0
        elif x in ['nadh']:
            w = 0 # second axis
            ax2 = axs[w].twinx()
            ax2.plot(sol.t, sol.y[i], lw=1.5, label=x, c='black')
            ax2.scatter(sol.t, sol.y[i], s=1.3, c='black')
            ax2.set_ylabel(x)
            continue
        elif x in ['triose_pool', 'pep', 'pyruvate']: w = 2
        elif x in ['lactate_in', 'acid']: w = 3
        else: continue #w = 3

        # if x in ['acid', 'n_glut4_mem', 'g6p', 'f16bp', 'triose_pool', 'pep']: w = 1
        # elif x in ['pyruvate', 'lactate_in', 'nadh']: w = 0
        # else: w = 2
        # if x == 'g_in': 2 #continue
        axs[w].plot(sol.t, sol.y[i], lw=1.5, label=x)
        axs[w].scatter(sol.t, sol.y[i], s=1.3)
    axs[0].legend()
    axs[1].legend()
    axs[2].legend()
    axs[3].legend()
    f.show()
