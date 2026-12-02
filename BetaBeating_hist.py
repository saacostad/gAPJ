import numpy as np
import matplotlib.pyplot as plt
import subprocess
import pandas as pd
import shutil
import argparse                 # Will be used mainly to select if we're creating nominal, errors or errors+corrections systems



# We'll parse the IP 
parser = argparse.ArgumentParser()
# -- Choose which system to simulate
parser.add_argument(
        "-a", "--accelerator",
        help="Which accel to use",
        dest="accelerator",
    )
parsed_args = parser.parse_args()
accelerator = parsed_args.accelerator if parsed_args.accelerator else ""

commands_to_use = "commands_FCC" if accelerator[:-1] == "FCC" else "commands_LHC"
print("Using commands: ", commands_to_use)


N = 500
error_counter = 0
outlier_treshold = 0.075
big_beta_treshold = 0.5
assymetry_treshold = 1.0

df = pd.DataFrame(columns=["x_before", "y_before", "x_after", "y_after", "outlier_flag", "big_beta_flag", "assymetry_flag"])


for i in range(N):

    print(f"\n========== Run {i + 1}/{N} ==========\n")

    try:
        result = subprocess.run(
            ["bash", commands_to_use],
            capture_output=True,
            text=True,
            check=True
        )

        last_line = result.stdout.splitlines()[-1]


        row = [float(x) for x in last_line.split()]

        # Check residual betas outliers
        if row[2] > outlier_treshold or row[3] > outlier_treshold:
            row += [1]
            shutil.copytree(
                    f"outputs/{accelerator}/errors/APJ/",
                    f"tests/{accelerator}/outliers/{i}/"
                    )

            shutil.copy(
                    f"inputs/{accelerator}IR_errors.madx",
                    f"tests/{accelerator}/outliers/{i}/"
                    )

            shutil.copy(
                    f"inputs/{accelerator}IR_errors+corrections.madx",
                    f"tests/{accelerator}/outliers/{i}/"
                    )
        else:
            row += [0]

        # Check big initial betas
        if row[0] > big_beta_treshold and row[1] > big_beta_treshold:
            row += [1]
        else:
            row += [0]
        
        # Check Assymetries
        if abs(row[0] - row[1]) > assymetry_treshold*min(row[0:2]):
            row += [1]
        else:
            row += [0]      

        print("Row to add")
        print("bx_bef \t by_bef \t bx_aft \t by_aft \t outlier \t big_bet \t assym")
        print(row)
        df.loc[len(df)] = row 

    except subprocess.CalledProcessError as e:
        print(f"\nPipeline failed on iteration {i + 1}")
        print(f"Return code: {e.returncode}")
        error_counter += 1
        continue

    else:
        print(f"\nIteration {i + 1} completed successfully!")


    if i % 100 == 0:
        print(f"SAVED DATA ON ITERATION {i}")
        df.to_csv(f"tests/{accelerator}/data_{i}.csv", index=False)



print("="*20)
print("FINISHED HISTOGRAM")
print("# of simulations: ", N - error_counter)

print(f"SAVED DATA")
df.to_csv(f"tests/{accelerator}/data_{N}.csv", index=False)

