"""
This script calculates the APJ variables from the trackone file
TODO: I'm planning to add a Xtrack output file parser too
"""

import tfs as tfs    # To read the twiss files
import pandas as pd     # To get rid of the tfs that are ugly

# These two always go
import numpy as np  
import matplotlib.pyplot as plt

# self-made modules
from modules.APJ.ActionPhaseJump import calculate_APJ   
from modules.APJ.orbit_tools import avermax_2017, avermax_2022
from modules.data_tools.simulateSystem_parser import create_parser, parse_system # To parse the code's parameters
from modules.data_tools.read_exp_tbt import read_exp_tbt

# Parceros
import tomllib                  # This is to parse the config file
import argparse
from pathlib import Path

print("""
\tA C T I O N   A N D   P H A S E   J U M P
\tVersion alpha
""" )



# ---------------------------------------------
#           FUNCTION TO SAVE DATA
# ---------------------------------------------
def save_APJ_var(plane, s, NAMES, var, name):
    """ Creates the APJ_var.sdds file in the same format as the OG APJ """

    global save_path 

    with open(f"{save_path}{name}", 'w') as f:
        
        for row in range(s.shape[0]):

            f.write(f'{plane} "{NAMES[row]}" {s[row]} {var[row]}\n')

    print(f"----> saved {save_path}{name}")


# --------------------------------
#       PARSING CONFIG 
# --------------------------------
# -- Parse command line

print("Parsing system...")

parser = argparse.ArgumentParser()
create_parser(parser)
parsed_args = parser.parse_args()

system = parse_system(parsed_args)

# Where to find the data to work with
dic_key = 'Nominal' if system == 'N' else 'Errors' if system == 'E' else 'Corrections' if system == 'C' else 'Invalid'

system_config = None        # Configuration dict for special case use
nominal_config = None        # Configuration dict for special case use

# Read the config file and save it 
print(f"Parsing config file arguments in {parsed_args.config_file}...")
with open(parsed_args.config_file, "rb") as f:

    # We only need the nominal and system's data
    general_config = tomllib.load(f)

    # The mode to be using: simulation or experimental data
    mode = general_config["mode"]
    exp_data_path = general_config["exp_data_path"]
        
    nominal_config = general_config["NominalSystem"]
    system_config = general_config[f"{dic_key}System"]


print(f"Read from NominalSystem and {dic_key}System entry")

reference_bpm = system_config["ref_bpm"]      # The s_e from where we'll select the avermax orbits

# Paths

twiss_path = nominal_config["main_output_path"] + "/" +  nominal_config["measure_path"] + ".parquet"  # The twiss files to use    
save_path = system_config["main_output_path"] + "/" + system_config["APJ_path"]                       # Where to save the APJ files

# The arcs of IP2 so we calculate the avermax traj
arc =system_config["left_arc"] 
rightArc = system_config["right_arc"]

plot = system_config["plot_APJ"]

_treshold = system_config["avermax_TH"]      # Treshold to use for avermax calc

AVM_alg = system_config["avermax_algorythm"]



# ----------------------
# Command line parsing
# ----------------------
arg = parsed_args   # An alias just so I can write this faster

# Parse the command line if needed
if not arg.use_config:
    print("--> Parsing command line arguments")
    
    reference_bpm = arg.ref_bpm if arg.ref_bpm else reference_bpm
    twiss_path = arg.twiss_path if arg.twiss_path else twiss_path
    save_path = arg.main_output_path if arg.main_output_path else save_path
    arc[0] = arg.left_arc_start if arg.left_arc_start else arc[0]
    arc[1] = arg.left_arc_end if arg.left_arc_end else arc[1]
    rightArc[0] = arg.right_arc_start if arg.right_arc_start else rightArc[0]
    rightArc[1] = arg.right_arc_end if arg.right_arc_end else rightArc[1]
    mode = arg.mode if arg.mode else mode
    exp_data_path = arg.exp_data_path if arg.exp_data_path else exp_data_path

    # Sanity check for mode
    if mode.lower() in ["simulation", "sim", "experimental", "exp"]:
        mode = mode.lower()

        if mode == "sim": mode = "simulation"
        if mode == "exp": mode = "experimental"
    else: 
        print("Invalid mode set", mode, "\n Setting default SIMULATION mode")
        mode = "sim"



# --------------------------------
#       LECTURA DEL TWISS
# --------------------------------

print(f"Reading twiss data from {twiss_path}")

twiss_data = pd.read_parquet(twiss_path)




    

# --------------------------------
#       LECTURA DEL TRACKONE
# --------------------------------

# Here we read the trackone file. If the system is simulated, we have a default .parquet
if mode == "simulation":
    trackone_path = system_config["main_output_path"]+ "/" + system_config["track_path"] + ".parquet"     # The original trackone path
else:
    # But if the data is simulated, then we have a user-defined path
    trackone_path = exp_data_path


# Messages to check the state of the script
print(f"Reading turn-by-turn data from {trackone_path}...")

"""
Something like this if we were reading original trackone files
# Se lee el TrackOne
# to_data = read_tbt(trackone_path)         
# Extraemos los datos
particle = to_data.matrices[0]

Xs = pd.DataFrame(particle.X)
Ys = pd.DataFrame(particle.Y)
"""


if mode == "simulation":
    # Read the .parquet data
    data = pd.read_parquet(trackone_path, engine="pyarrow")

    # Create 2 different dataframes for each axis
    Xs = data[data["PLANE"] == "x"].drop(columns="PLANE")
    Ys = data[data["PLANE"] == "y"].drop(columns="PLANE")

    # We'll re-index
    Xs = Xs.set_index("NAME")
    Ys = Ys.set_index("NAME")
else:
    Xs, Ys = read_exp_tbt(trackone_path)



# -- FILTERING THE TWISS DATA
# Filtro el twiss para que tenga los mismos elementos que el trackone
twiss_data = (
    twiss_data
    .set_index("NAME")
    .loc[Xs.index.str.lower()]
)

#   TODO: maybe check the longitudinal position too, but so far, we can live without that 


# -------------------------------------------------
#       HACEMOS LA TRAYECTORIA DIFF 
#       we get rid of the closed trajectory, 
#       specially important for experimental data
# -------------------------------------------------

print("Fitering betatron motion...")

# Calculamos el promedio en cada BPM
Xs_mean = Xs.mean(axis = 1).to_numpy()
Ys_mean = Ys.mean(axis = 1).to_numpy()
 

# TODO: without errors it works amazingly good if we add the mean
# HACK: well there are still jumps but not that big. At least this will work to generalize the APJ
Xs_new = Xs - Xs_mean[:, np.newaxis]
Ys_new = Ys - Ys_mean[:, np.newaxis]


Xs = Xs_new
Ys = Ys_new


# Obtenemos los elementos en las optics de momento
optics_elements_names = Xs.index

# ----------------------------------------------
#       REGRESIÓN DE LAS ÓRBITAS 
#  Por cada turn, vamos a ajustar acción y fase 
# ----------------------------------------------


if AVM_alg == 2017: 
    avermax_x, avermax_y = avermax_2017(twiss_data, Xs, Ys, 
                                   arc, reference_bpm.lower(), _treshold,
                                   log = True)
elif AVM_alg == 2022: 
    avermax_x, avermax_y = avermax_2022(twiss_data, Xs, Ys, 
                                   arc, reference_bpm.lower(), _treshold,
                                   log = True)


# Guardamos otros datos importantes
S = np.array(list(twiss_data["S"]))
NAMES = list(twiss_data.index)

# S = np.array(list(twiss_data["S"]))
# NAMES = list(twiss_data.index)

zeros_list = np.zeros_like(S)
ones_list = np.ones_like(S)


Jx, Jy, deltax, deltay  = calculate_APJ(twiss_data, avermax_x, avermax_y, last_APJ = True, arcs=[arc, rightArc])


print(f"-> Saving APJ files in {save_path}...")
Path(f"{save_path}").mkdir(parents=True, exist_ok=True) # Create the required folders if needed
save_APJ_var(0, S, NAMES, Jx, "HAction.sdds")
save_APJ_var(0, S, NAMES, deltax, "HPhase.sdds")
save_APJ_var(1, S, NAMES, deltay, "VPhase.sdds")
save_APJ_var(1, S, NAMES, Jy, "VAction.sdds")

# TODO: make this avermax saving be done only if user wants it 
names = twiss_data.index
s = twiss_data["S"]
avermax_data = pd.DataFrame({"NAME": names, "S": s, "X": avermax_x, "Y": avermax_y})

tfs.write(f"{save_path}avermax.tfs", avermax_data)


print(""" 
\t\tF i n i s h e d   A P J   c a l c u l a t i o n
\t\t                                  Version alpha""" )


# Plot if desired
if plot:
    print("\n--> Plotting APJ variables\n")
    plt.plot(S, Jx)
    plt.title(f"Jx {dic_key}")
    plt.grid()
    plt.show()

    plt.plot(S, Jy)
    plt.title(f"Jy {dic_key}")
    plt.grid()
    plt.show()

    plt.plot(S, deltax)
    plt.title(f"dx {dic_key}")
    plt.grid()
    plt.show()

    plt.plot(S, deltay)
    plt.title(f"dy {dic_key}")
    plt.grid()
    plt.show()


