import numpy as np
import matplotlib.pyplot as plt

import glycolysis.glycolosis_model as gm
import glycolysis.simulate as sim
from glycolysis.glycolosis_model import params

# define starting conditions
# for kinetic parameters of enzymes see parameter file glycolysis/pars.yml
conc_t0 = dict(
    n_glut4_mem = 0.1, # 10% of avail GLUT4 transporters located on membrane
    g_in = 0.2, # low intracellular glucose conc (mM)
    g6p = 0., # hexose-monophosphate pool (neg feedback hk) (mM)
    f16bp = 0., # fructose-bisphospate - last step investment phase (low at rest) (mM)
    atp = 3.0, # atp pool (heavily buffered, physiological range ~3–8 mM) (mM)
    nadh=0.,  # nad/nadh redox system - starting with low conc of nadh
    acid = 0., # pH indicator - no accumulated acid initially, build up due to atp hydrolysis (pH inhibiting pfk)
    triose_pool = 0, # DHAP, GAP... up to 2-PG
    pep = 0, # phosphoenolpyruvute as substrate of final reaction (PK)
    pyruvate = 0., # glycolysis end-product -> pass on to LDH / PFK (mito)
    lactate_in = 0 # intracellular lactate conc (zero initially), buils up -> exported to extracellular/vascular compartment
)

# check starting conditions for errors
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

### run simulation

# prep input
y0 = list(conc_t0.values())
labs = conc_t0.keys()

# define time points
nt=200
t_span = (0.0, nt)
t_eval = np.linspace(*t_span, int(nt))

# init model and run simulation
model = gm.GlycolysisModel(gm.params)
sol = sim.simulate(model, y0, t_span, t_eval)


# plot time evolution of model components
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

        axs[w].plot(sol.t, sol.y[i], lw=1.5, label=x)
        axs[w].scatter(sol.t, sol.y[i], s=1.3)
    axs[0].legend()
    axs[1].legend()
    axs[2].legend()
    axs[3].legend()
    f.show()
