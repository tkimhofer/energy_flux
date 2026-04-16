from scipy.integrate import solve_ivp

def simulate(model, y0, t_span, t_eval):
    return solve_ivp(model.rhs, t_span, y0, t_eval=t_eval)