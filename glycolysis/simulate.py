from scipy.integrate import solve_ivp

def simulate(model, y0, t_span, t_eval, method="RK45", **kwargs):
    """Run simulation

    Args:
        model: object with rhs(t, y)
        y0: initial state
        t_span: (t0, tf)
        t_eval: evaluation time points
        method: integration method (RK45, BDF, LSODA, etc.)
        **kwargs: passed to solve_ivp (rtol, atol, max_step, etc.)
    """
    return solve_ivp(
        model.rhs,
        t_span,
        y0,
        t_eval=t_eval,
        method=method,
        **kwargs
    )