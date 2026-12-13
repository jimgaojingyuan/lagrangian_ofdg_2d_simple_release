import numpy as np

gamma = 1.4

def prim2cons(rho, u, p):
    E = p/(gamma - 1) + 0.5*rho*u**2
    return np.array([rho, rho*u, E])

def cons2prim(U):
    rho, mom, E = U
    u = mom/rho
    p = (gamma - 1)*(E - 0.5*mom*u)
    return rho, u, p

def flux(U):
    rho, u, p = cons2prim(U)
    return np.array([rho*u, rho*u**2 + p, (U[2] + p)*u])

def wave_speeds(UL, UR):
    rhoL, uL, pL = cons2prim(UL)
    rhoR, uR, pR = cons2prim(UR)
    cL = np.sqrt(gamma*pL/rhoL)
    cR = np.sqrt(gamma*pR/rhoR)
    return min(uL - cL, uR - cR), max(uL + cL, uR + cR)

def hll_flux(UL, UR, SL, SR):
    if SL >= 0:
        return flux(UL)
    if SR <= 0:
        return flux(UR)
    return (SR*flux(UL) - SL*flux(UR) + SL*SR*(UR - UL))/(SR - SL)

def hllc_flux(UL, UR, SL, SR):
    if SL >= 0:
        return flux(UL)
    if SR <= 0:
        return flux(UR)

    rhoL, uL, pL = cons2prim(UL)
    rhoR, uR, pR = cons2prim(UR)
    mL = rhoL*(SL - uL)
    mR = rhoR*(SR - uR)
    Sstar = (pR - pL + mL*uL - mR*uR)/(mL - mR)
    pstar = pL + mL*(Sstar - uL)

    if Sstar >= 0:
        U, S, u, p, m = UL, SL, uL, pL, mL
    else:
        U, S, u, p, m = UR, SR, uR, pR, mR
    rho_star = m/(S - Sstar)
    E_star = ((S - u)*U[2] - p*u + pstar*Sstar)/(S - Sstar)
    Ustar = np.array([rho_star, rho_star*Sstar, E_star])
    return flux(U) + S*(Ustar - U)

def max_speed(U, w=0):
    rho, u, p = cons2prim(U.T)
    assert np.all(rho > 0) and np.all(p > 0)
    return np.max(np.abs(u - w) + np.sqrt(gamma*p/rho))

def face_fluxes(Q, solver):
    # Q includes one ghost cell at each end.
    F = np.empty((len(Q) - 1, 3))
    for j in range(len(F)):
        SL, SR = wave_speeds(Q[j], Q[j+1])
        F[j] = solver(Q[j], Q[j+1], SL, SR)
    return F
