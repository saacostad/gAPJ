"""
This script is in charge of calculating the APJ corrections according to the general formalism
"""

# The must-be packages
import numpy as np 
import pandas as pd
from scipy.optimize import least_squares

# The math package for calculation
from modules.APJ.matricial_system import createSystem_base2 as evaluateSystem   # This is the left hand side of the equation
from modules.APJ.matricial_system import CreatePropagationElements as createPropagationElements   # This is the left hand side of the equation

# Packages for command input
import argparse                 # Will be used mainly to select if we're creating nominal, errors or errors+corrections systems
import tomllib                  # This is to parse the config file
from modules.data_tools.simulateSystem_parser import create_parser, parse_system  # To parse the code's parameters

print("""
      \t\tC O R R E C T I O N S   C A L C U L A T I O N
      \t\t              version alpha                   

Using the APJ general formalism""")

# ----------------------------
# Parse config file arguments
# ----------------------------

print("Parsing system...")

parser = argparse.ArgumentParser()
create_parser(parser)
parsed_args = parser.parse_args()

lattice_config = None       # Configuration dict for general use
nomi_config = None
errs_config = None
cors_config = None

# Read the config file and save it 
print(f"Parsing config file arguments in {parsed_args.config_file}...")
with open(parsed_args.config_file, "rb") as f:

    general_config = tomllib.load(f)

    lattice_config = general_config[f"LatticeFiles"]
    nomi_config = general_config[f"NominalSystem"]
    errs_config = general_config[f"ErrorsSystem"]               # We need both systems: to know where the files are
    cors_config = general_config[f"CorrectionsSystem"]          # And to then know where to output

print(f"Read from LatticeFiles, ErrorsSystem and CorrectionsSystem entries")

# For the command line parsing
arg = parsed_args

# Path of the output files we'll be dealing with
out_path = errs_config["main_output_path"] + "/APJ" if not arg.sequence_path else arg.sequence_path
MUXpath = out_path + "/HAction.sdds"
MUYpath = out_path + "/VAction.sdds"
PHASEXpath = out_path + "/HPhase.sdds"
PHASEYpath = out_path + "/VPhase.sdds"

# Path of the integrals file from where to get the lattice functions
nomi_out_path = nomi_config["main_output_path"] if not arg.twiss_path else arg.twiss_path
integrals_path = nomi_out_path + "/" + nomi_config["integrals_path"] + ".parquet"

# Correction settings
cors_config["left_arc"][0] = float(arg.left_arc_start) if arg.left_arc_start else cors_config["left_arc"][0] 
cors_config["left_arc"][1] = float(arg.left_arc_end) if arg.left_arc_end else cors_config["left_arc"][1] 
cors_config["right_arc"][0] = float(arg.right_arc_start) if arg.right_arc_start else cors_config["right_arc"][0] 
cors_config["right_arc"][1] = float(arg.right_arc_end) if arg.right_arc_end else cors_config["right_arc"][1]
cors_config["modifications_path"] = arg.modifications_path if arg.modifications_path  else cors_config["modifications_path"]
ip = arg.ip if arg.ip  else cors_config["ip"]


# Number of correction quadrupoles / 2
N = int(len(cors_config["correction_quadrupoles"]) / 2)






# ---------------------------------------------
#       MAIN FUNCTIONS OF THE SCRIPT
# ---------------------------------------------

# We'll create a function to calculate the APJ parameters easily
def get_APJ_parameter(path, axis, 
                      left_arc, right_arc, 
                      _ip = ip, _ip_s = 0.0):
    """ Given a sdds file with the APJ calculations, it formats it on the region of interest, filters the axis to deal with, 
    and calculates the average of this parameter on the arc. 

    Returns the average value of the important parameter """
    
    # Which columns we'll be looking for
    filter = 0 if axis == 'X' else 1
    
    # Values list
    left_values = []
    right_values = []
    ip_value = None


    # These saving vars will be used to get the BPMs' values around the IP without having to do 2 foor loops
    bpmsw_values = list()
    prev_val = 0 
    at_ip_now = 1


    with open(path, 'r') as file:

        # Iterate the file
        lines = file.readlines()


        for line in lines:
            
            # Separate each column
            data = line.split()
            
            # Get the data from the line
            axis_val = int(data[0])
            value = float(data[-1])
            s = float(data[2])

            # Check if it belongs to any of the interest regions/filters
            if axis_val == filter:
                prev_val = value
                if left_arc[0] <= s <= left_arc[1]:
                        left_values.append(value)
                elif right_arc[0] <= s <= right_arc[1]: 
                    right_values.append(value)

                elif data[1] == f'"{_ip}"': 
                    ip_value = value                    # Save the value at ip
                
                # Here, we save the data from the bpmsw
                elif s > _ip_s and at_ip_now:

                    bpmsw_values = (prev_val + value) / 2.0       # They should be the same anyways
                    at_ip_now = 0                       # Set back the flag to 0


    # If we don't have a direct mesurement at ip, then use the bpmsw measurement 
    if ip_value == None: 
        ip_value = bpmsw_values
       

    # Return the mean of the values encountered
    return np.mean(left_values), np.mean(right_values), ip_value, bpmsw_values




def get_observed_system(mxp, myp, pxp, pyp, 
                        where = "arcs", ip_s = None):
    """ Given the 4 APJ .sdds paths, this function gets the values of each one of the APJ variables and,
    according to the theory, creates the right hand side vector to be solved by the system of equations 
    
    where: "arcs" for left-right arc analysis, "left" for left arc - ip analysis, "right" for ip - right arc analysis

    OUTPUT: np.array with the constants of RHS  |   value of delta_0x   |   value of delta_0y"""

    # Obtenemos acciones y fases para eje x
    J0x, J1x, JxIP, bpmsw_Jx = get_APJ_parameter(mxp, 'X', leftArc, rightArc, ip_s)
    P0x, P1x, PxIP, bpmsw_Px = get_APJ_parameter(pxp, 'X', leftArc, rightArc, ip_s)

    # Igualmente para el eje y
    J0y, J1y, JyIP, bpmsw_Jy = get_APJ_parameter(myp, 'Y', leftArc, rightArc, ip_s)
    P0y, P1y, PyIP, bpmsw_Py = get_APJ_parameter(pyp, 'Y', leftArc, rightArc, ip_s)


    def calculate_S_contribution(J0, J1, P0, P1):
        """ Calculates the \\sin(\\psi_s) contribution according to the system of equations """
        return np.sqrt(J1/J0)*np.cos(P1) - np.cos(P0)

    def calculate_C_contribution(J0, J1, P0, P1):
        """ Calculates the \\cos(\\psi_s) contribution according to the system of equations """
        return -np.sqrt(J1/J0)*np.sin(P1) + np.sin(P0)
    
    if where == "arcs":
        # We calculate the RHS constants for the arcs
        _J0x, _J1x, _P0x, _P1x = J0x, J1x, P0x, P1x
        _J0y, _J1y, _P0y, _P1y = J0y, J1y, P0y, P1y
    elif where == "left":
        # Or for the left/right regions
        _J0x, _J1x, _P0x, _P1x = J0x, JxIP, P0x, PxIP
        _J0y, _J1y, _P0y, _P1y = J0y, JyIP, P0y, PyIP
    elif where == "right":
        _J0x, _J1x, _P0x, _P1x = JxIP, J1x, PxIP, P1x
        _J0y, _J1y, _P0y, _P1y = JyIP, J1y, PyIP, P1y

    SinCont_X = calculate_S_contribution(_J0x, _J1x, _P0x, _P1x)
    cosCont_X = calculate_C_contribution(_J0x, _J1x, _P0x, _P1x)
    SinCont_Y = calculate_S_contribution(_J0y, _J1y, _P0y, _P1y)
    cosCont_Y = calculate_C_contribution(_J0y, _J1y, _P0y, _P1y)

    # Return the RHS vector
    return np.array([SinCont_X, cosCont_X, SinCont_Y, cosCont_Y]), _P0x, _P0y



# TODO: make this function read the original twiss files
def get_quadrupoles_lattice_functions(path, QPlist, _ip = ip):
    """ Function that reads the integrals file generated and filters out the beta and phi functions
    for the quadrupoles that are being used at the moment """
    
    # Read the original data
    int_data = pd.read_parquet(path) 

    # We'll also return the s value of the IP, so that we can get the IPs around it
    ip_s = int_data.loc[int_data["NAME"] == _ip ]["S"].values[0]     # Get the ip index.
  
    # Select only the desired rows
    df = int_data[np.isin(int_data["NAME"], QPlist)]

    df["MUX"] *= 2.*np.pi
    df["MUY"] *= 2.*np.pi    
  
    # Return given dataframe
    return df, ip_s



"""
=================================================================
        MAIN EXECUTION OF THE SCRIPT
=================================================================
"""

# TODO: this is kindda bad practrice, the whole system parsing should be here too but well, anyways
if __name__ == '__main__':
    
    print("\nPreparing system...")

    leftArc, rightArc, QUADRUPOLES_SELECTION = cors_config["left_arc"], cors_config["right_arc"], cors_config["correction_quadrupoles"]

    print(f"  -> Using arcs on s = ({leftArc[0]}, {leftArc[1]}) U ({rightArc[0]}, {rightArc[1]})")
    print(f"  -> Correction quadrupoles = {QUADRUPOLES_SELECTION}")
    
    print("\nCreating system...")

    # ------------------
    # Create the LHS 

    print("  -> Creating LHS of system of equations")
    print(f"  \\__ Getting correction quadrupoles optical parameters from {integrals_path}")


    # GET THE WHOLE DATA OF THE ELEMENTS
    # -----------------------------------
    latticeDF, ip_s = get_quadrupoles_lattice_functions(integrals_path, QUADRUPOLES_SELECTION)
    print(f"  \\__ Retreived the {ip} s position s_{ip} = {ip_s}")


    # ------------------
    # Create the RHS

    print("  -> Creating RHS of system of equations")
    # Initial guess for the errors
    ERR_init = np.zeros(len(QUADRUPOLES_SELECTION))

    # First, we get the right hand side vector of the system 
    RHS, delta0_x, delta0_y = get_observed_system(MUXpath, MUYpath, PHASEXpath, PHASEYpath)

    RHS_L, delta0_x_L, delta0_y_L = get_observed_system(MUXpath, MUYpath, PHASEXpath, PHASEYpath, where = "left", ip_s = ip_s)
    RHS_R, delta0_x_R, delta0_y_R = get_observed_system(MUXpath, MUYpath, PHASEXpath, PHASEYpath, where = "right", ip_s = ip_s)




    # RETREIVE THE DATA OF THE GENERAL SYSTEM
    # ----------------------------------------
    Knom = latticeDF['K'].to_numpy()            # Nominal quadrupole strengths
    L = latticeDF['L'].to_numpy()               # Length of the quadrupole (so we know where to integrate)

    BETX = latticeDF['BETX'].to_numpy()         # Nominal entrance beta functions
    BETY = latticeDF['BETY'].to_numpy()
    
    MUX = latticeDF['MUX'].to_numpy()           # Phase advance on the entrance
    MUY = latticeDF['MUY'].to_numpy()
    
    ALPX = latticeDF['ALFX'].to_numpy()         # Alfa on the entrance
    ALPY = latticeDF['ALFY'].to_numpy()

    # CREATION OF THE NOMINAL PROPAGATION SYSTEM
    # -------------------------------------------
    Mx, ux, vx = createPropagationElements(BETX, MUX, ALPX, Knom, L, 1)
    My, uy, vy = createPropagationElements(BETY, MUY, ALPY, Knom, L, -1)
  


    # DO THE SAME BUT FOR THE LEFT AND RIGHT SIDE OF THE IP
    # -------------------------------------------
    # -- Here we separate this data on the left and right side of the IR 
    Knom_L, Knom_R = Knom[:N], Knom[-N:]
    BETX_L, BETX_R = BETX[:N], BETX[-N:]
    BETY_L, BETY_R = BETY[:N], BETY[-N:]
    MUX_L, MUX_R = MUX[:N], MUX[-N:]
    MUY_L, MUY_R = MUY[:N], MUY[-N:]   
    ALPX_L, ALPX_R = ALPX[:N], ALPX[-N:]
    ALPY_L, ALPY_R = ALPY[:N], ALPY[-N:]

    Mx_L, ux_L, vx_L = createPropagationElements(BETX_L, MUX_L, ALPX_L, Knom_L, L[:N], 1)
    My_L, uy_L, vy_L = createPropagationElements(BETY_L, MUY_L, ALPY_L, Knom_L, L[:N], -1)

    Mx_R, ux_R, vx_R = createPropagationElements(BETX_R, MUX_R, ALPX_R, Knom_R, L[-N:], 1)
    My_R, uy_R, vy_R = createPropagationElements(BETY_R, MUY_R, ALPY_R, Knom_R, L[-N:], -1)
   


    # ------------------------------------------------
    #   SOLUTION OF THE SYSTEM
    # ------------------------------------------------

    # Define the residual function for the Least squares
    def residual(K):
        global Qx, Qy

        # We create the constants for both axis
        Sx, Cx = evaluateSystem(Mx, ux, vx, K, delta0_x, axis = 'X')
        Sy, Cy = evaluateSystem(My, uy, vy, K, delta0_y, axis = 'Y')

        Sx_L, Cx_L = evaluateSystem(Mx_L, ux_L, vx_L, K[:N], delta0_x_L, axis = 'X')
        Sy_L, Cy_L = evaluateSystem(My_L, uy_L, vy_L, K[:N], delta0_y_L, axis = 'Y')
        
        Sx_R, Cx_R = evaluateSystem(Mx_R, ux_R, vx_R, K[-N:], delta0_x_R, axis = 'X')
        Sy_R, Cy_R = evaluateSystem(My_R, uy_R, vy_R, K[-N:], delta0_y_R, axis = 'Y') 
        
        # Return the residual
        return np.array([Sx, Cx, -Sy, -Cy, Sx_L, Cx_L, -Sy_L, -Cy_L, Sx_R, Cx_R, -Sy_R, -Cy_R]) - np.concatenate((RHS, RHS_L, RHS_R))


    print("\nSolving the system...")

    """ CALCULATE THE ERRORS STIMATIONS """
    ERR_estimations = least_squares(residual, ERR_init, ftol = 1e-15).x 

    print("="*25)
    print("\nErrors estimation: \n")
    
    for i in range(len(ERR_estimations)):
        print(f"\t{QUADRUPOLES_SELECTION[i]}:  {ERR_estimations[i]:.2g}")

    # Write to the file
    # Build lookup dictionary
    err_dict = dict(zip(QUADRUPOLES_SELECTION, ERR_estimations))
    
    print(f"\n  -> Writting errors + corrections to {cors_config["modifications_path"]}")
    
    # TODO: improve this writting process so it is clearer

    # Read and modify file
    with open(cors_config["modifications_path"], "r") as f:
        lines = f.readlines()

    new_lines = []

    for line in lines:
        # Get the quadrupole name
        quad_name = line.split("\t")[0]

        if quad_name in err_dict:

            # Get the correction, original value and new value
            err = err_dict[quad_name]
            or_val = float(line.split("\t")[1])
            new_val = err + or_val
                
            print(f"  \\__ {quad_name}: {or_val:.3g} + {err:.2g} = {new_val:.3g}")

            # Remove trailing semicolon/newline, append new term, add semicolon back
            parts = line.strip().split("\t")    # Get the cols of the file
            parts[1] = str(new_val)
            line = "\t".join(parts) 
            line = line + "\n"

        new_lines.append(line)

    # Write back
    with open(cors_config["modifications_path"], "w") as f:
        f.writelines(new_lines)


    print("Finished writing to file")
