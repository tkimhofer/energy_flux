### what is the ATP demand given muscle work
## muscle work: mechanical power (P) with unit Watt (W)
# “150 W on a bike should correspond to ATP demand X”
# ... bridge between external physiology and internal metabolite conc


#### WATT -> RATE OF ENERGY ("WORK"): energy over time (eg defined by ergometer)
# 1 W  = 1 J/s

# going with cycling power as it can be measured in gym easily
# efficiency term (nu)-> muscle work is not very efficient (20-30%, also depending on exercise type and training status)
# nu = 0.25
# P_muscle = P / nu [J/s]
# gibbs free energy for single atp hydrolysis (Gd): 45-60 kJ/mol (in vivo)
# atp required for resp work:
# atp = P_muscle / Gd [mol/s]

## example
P = 100 #W (cycling)
mu = 0.25 # power efficiency
Gd_atp = 50000 # J/mol
P_musc = P / mu
atp = (P_musc / Gd_atp) * 1000 #  8 mmol/s (= 8 mol/s * 1000)

def atp_demand_workout(P:float, mu:float, Gd_atp = 50000):
    ''' calculation atp demand given performed work (transfer of energy):
    W: work, transfer of energy (physics: W [J, Joules] = force [N, Newton] x displacement [m, meters] in direction of force**)
    ** cos(theta) -> geometric projection (how much force actually counts / contributes to motion)

    Args:
        P: power demand (unit: Watt = Jules/second), speed at which work is performed, e.g., measured by ergometer (P_mech)
        mu: muscle efficiency factor (0-1, e.g., cycling: between 0.20 and 0.25): mu = P_mech / P_metabolic
        Gd_atp: Gibb's free energy of atp hydrolysis (atp->adp) [kJ/mol]
    Returns:
        the number of atp molecules required for satisfying P
    '''
    P_musc = P / mu
    atp = P_musc / Gd_atp
    return atp * 1000 # mmol/s

# atp_demand_workout(120, 0.20)

# kcal -> ENERGY UNIT, ie TOTAL ENERGY CONSUMED/EXPENDED
# example: x_1h = x kcal consumed in 1h
# 1 kcal=4184 J
# P_met [W=J/s] = x_1h * 4184 / (60*60)
# atp turnover the same for W

# mets (metabolic equivalents) -> metabolic rate unit for entire system (not compartment)
# 1 MET ≈ 1 kcal/(kg⋅h) -> resting metabolic rate
# this based on average 3.5 mL Oxygen consumption per min and kg body weight
# mets are established in lab by measuring oxygen consumption (VO2) and linking this to energy:
# 1 L O2 ≈ 5 kcal burned -> VO2 * 5 = kcal / min
# these are tabulated values and used when no power measurement can be provided, like for weight lifting or
# tennis, etc (all where activity is intermittend and skill based) mets are likely misleading
# (MET assumes steady energy turnover, but many sports center on anaerobic bursts, phosphocreatine usage or
# glycolytic spikes)
