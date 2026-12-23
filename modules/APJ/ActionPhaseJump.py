""" 
This module contains all the functions needed to calculate the Action and Phase Jumps
"""

import numpy as np 
import warnings         # So I get prettier warnings
import cvxpy as cp      # Convex solver for the TV fit of J and delta
from scipy import sparse                    # Sparse matrices for the fit

# Custom warning to make everything cleaner
def custom_warning(message, category, filename, lineno, file=None, line=None):
    print(f" -W- {filename.split('/')[-1]}{lineno} → {message}")

warnings.showwarning = custom_warning



# -----     CALCULATION USING THE 2009 FORMULAS
def calculate_J(BETA, PSI, Z):
    """
    Compute local action J for each adjacent BPM pair.
    """
    # Convert phase from turns to radians
    psi_rad = 2.0 * np.pi * PSI
    
    # Shift arrays for pair (i, i+1)
    beta_i = np.sqrt(BETA[:-1])          # sqrt(beta_i)
    beta_j = np.sqrt(BETA[1:])           # sqrt(beta_{i+1})
    z_i = Z[:-1]
    z_j = Z[1:]
    psi_i = psi_rad[:-1]
    psi_j = psi_rad[1:]
    dpsi = psi_j - psi_i
    
    # Avoid singularities 
    sin_dpsi = np.sin(dpsi)
    mask = np.abs(sin_dpsi) < 1e-12
    # sin_dpsi[mask] = np.sign(sin_dpsi[mask]) * 1e-12 
    

    # Action formula
    J = ((z_i / beta_i)**2 + (z_j / beta_j)**2 - (2.0 * np.cos(dpsi) * z_i * z_j / (beta_i * beta_j))) / (2.0 * sin_dpsi**2)
    
    return J


def calculate_delta(BETA, PSI, Z):
    """
    Compute local phase delta for each adjacent BPM pair.
    Returns: array delta of length N-1 (radians)
    """
    psi_rad = 2.*np.pi*PSI
    
    beta_i = np.sqrt(BETA[:-1])
    beta_j = np.sqrt(BETA[1:])
    z_i = Z[:-1]
    z_j = Z[1:]
    psi_i = psi_rad[:-1]
    psi_j = psi_rad[1:]
    
    numerator = (z_i / beta_i) * np.sin(psi_j) - (z_j / beta_j) * np.sin(psi_i)
    denominator = (z_i / beta_i) * np.cos(psi_j) - (z_j / beta_j) * np.cos(psi_i)    

    delta = np.arctan2(numerator, denominator)
    return delta




# -----     CALCULATION USING A MORE ROBUST FORMULA
def calculate_J_and_P(BETA, PSI, Z):
    """ Action J and Phase P calculation from the inversion formula """

    # Convert phase from turns to radians
    psi_rad = 2.0 * np.pi * PSI
    
    # -- Shift arrays for pair (i, i+1)

    # Get the beta functions
    beta_1 = np.sqrt(np.roll(BETA, -1))         
    beta_2 = np.sqrt(np.roll(BETA, 1))         

    # Get the reduces coordinates
    z_1 = np.roll(Z, -1) / beta_1               # This is the z_red on the original code
    z_2 = np.roll(Z, 1) / beta_2
    
    # Get the phases
    psi_1 = np.roll(psi_rad, -1)
    psi_2 = np.roll(psi_rad, 1)
    dpsi = psi_1 - psi_2

    # Avoid singularities 
    sin_dpsi = np.sin(dpsi)
    mask = np.abs(sin_dpsi) < 1e-12
    sin_dpsi[mask] = np.sign(sin_dpsi[mask]) * 1e-12
    
    # TODO: Find a way so the denominator cannot be 0
    A = (z_1 * np.sin(psi_2) - z_2 * np.sin(psi_1)) / (sin_dpsi)
    B = (z_2 * np.cos(psi_1) - z_1 * np.cos(psi_2)) / (sin_dpsi)

    # J will simply be (A^2 + B^2)/2
    J = (np.power(A, 2) + np.power(B, 2)) / 2.

    # Phase will be atan2(-A, B)
    P = np.arctan2(-A, B)

    # We'll make the first and last entries be equal to the second ones
    J[0] = J[1]
    J[-1] = J[-2]
    P[0] = P[1]
    P[-1] = P[-2]


    return J, P
    


# -----     LEAST-SQUARES FIT OF J AND DELTA (TOTAL VARIATION)
# TODO: check it again, it is not working that well sadly
def fit_APJ(BETA, PSI, Z, lam = None):
    """
    Fit the local action J(s) and phase delta(s) from the orbit Z(s) by
    minimizing a total-variation regularized least squares cost.

        Z_i = u_i sin(psi_i) - v_i cos(psi_i)

        F(u, v) = || Z - A [u; v] ||^2 + lam ( ||D1 u||_1 + ||D1 v||_1 )

    BETA: the beta function at the BPMs
    PSI:  the phase (in turns) at the BPMs
    Z:    the orbit at the BPMs
    lam:  the total-variation weight (None for the default choice)

    Returns: J and delta 
    """

    BETA = np.asarray(BETA, dtype = float)
    PSI = np.asarray(PSI, dtype = float)
    Z = np.asarray(Z, dtype = float)

    n = Z.shape[0]                     # Number of BPMs

    # Convert phase from turns to radians
    psi_rad = 2.0 * np.pi * PSI

    # Normalize the orbit to unit RMS 
    scale = np.sqrt(np.mean(Z**2))
    Z_fit = Z / scale

    # -- Build the linear data model Z = A [u; v]
    rows = np.concatenate([np.arange(n), np.arange(n)])
    cols = np.concatenate([np.arange(n), n + np.arange(n)])
    vals = np.concatenate([np.sin(psi_rad), -np.cos(psi_rad)])
    A = sparse.csr_matrix((vals, (rows, cols)), shape = (n, 2 * n))

    # -- Build the first difference matrix D1
    d_rows = np.concatenate([np.arange(n - 1), np.arange(n - 1)])
    d_cols = np.concatenate([np.arange(n - 1), np.arange(1, n)])
    d_vals = np.concatenate([np.ones(n - 1), -np.ones(n - 1)])
    D1 = sparse.csr_matrix((d_vals, (d_rows, d_cols)), shape = (n - 1, n))

    # -- Set up the convex TV problem and solve it with cvxpy
    # Default lam ~ 3x a 1% noise level: keeps spurious transitions away
    # while still catching J jumps of a few percent (see fit_APJ_lambda_scan)
    lam_eff = 0.03 if lam is None else lam
    x = cp.Variable(2 * n)
    u_expr = x[:n]
    v_expr = x[n:]
    # pnorm(., 1) is the sum of absolute values, i.e. the total variation
    cost = (cp.sum_squares(Z_fit - A @ x)
            + lam_eff * (cp.pnorm(D1 @ u_expr, 1) + cp.pnorm(D1 @ v_expr, 1)))
    prob = cp.Problem(cp.Minimize(cost))
    prob.solve(solver = cp.CLARABEL)

    # Check the solver status so a bad solve does not pass silently
    if prob.status not in ["optimal", "optimal_inaccurate"]:
        warnings.warn(f"APJ calculation: solver terminated with status '{prob.status}', the result may be unreliable")

    # -- Unpack the quadrature variables and rescale to physical units
    u = np.asarray(x[:n].value) * scale
    v = np.asarray(x[n:].value) * scale

    # -- Recover the physical APJ variables
    # J = (u^2 + v^2) / (2 beta) is >= 0 by construction, no constraint needed
    J = (np.power(u, 2) + np.power(v, 2)) / (2.0 * BETA)
    delta = np.arctan2(v, u)

    return J, delta




# TODO: this function could give an stimation of the jumps
def calculate_jump(s, apj_var, arc_left, arc_right):
    """ This function takes the left and right side arcs, one of the APJ variables
    and the S position of the measurements and calculates the jump """

    return 



def calculate_APJ(TWISS, X, Y, mean = False, last_APJ = False, arcs = None):
    """
    This function is in charge of calculating the Action and Phase Jumps given

    TWISS: the pandas dataframe that contains the beta and mu functions
    Z: the orbit's turn data
    """

    if last_APJ: 
        print(f"""STARTING APJ CALCULATION
        """)

    BETX = np.asarray(TWISS["BETX"].to_numpy())
    BETY = np.asarray(TWISS["BETY"].to_numpy())
    MUX = np.asarray(TWISS["MUX"].to_numpy())
    MUY = np.asarray(TWISS["MUY"].to_numpy())
    
    
    # This block is for the 2009 calculation formula
    # Jx = calculate_J(BETX, MUX, np.asarray(X))
    # Jy = calculate_J(BETY, MUY, np.asarray(Y))
    # px = calculate_delta(BETX, MUX, np.asarray(X))
    # py = calculate_delta(BETY, MUY, np.asarray(Y))


    # This block is for the new calculation formula
    Jx, px = calculate_J_and_P(BETX, MUX, np.asarray(X))
    Jy, py = calculate_J_and_P(BETY, MUY, np.asarray(Y))


    # This block of code uses the new fit method. 
    # Jx, px = fit_APJ(BETX, MUX, X, lam = .5)
    # Jy, py = fit_APJ(BETY, MUY, Y, lam = .5)



    if mean: 
        return np.mean(Jx), np.mean(Jy), np.angle(np.mean(np.exp(1j * px))), np.angle(np.mean(np.exp(1j * py))) 

    if last_APJ: 
        print(f"-> Finished APJ calculation")
        
        if arcs != None: 
            print("-> Stimated APJ jumps: TODO")

    return Jx, Jy, px, py


