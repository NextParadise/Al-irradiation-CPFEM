import matplotlib.pyplot as plt
import numpy as np
import os
import glob

output_file = 'result.csv' # output file

def plot_results(output_file):

    data = np.loadtxt(output_file, delimiter=',', skiprows=1)
    time = data[:, 0]
    total_evol = data[:, 1]
    S11 = data[:, 10]
    E11 = data[:, 19]


    plt.figure(figsize=(7, 6))
    plt.plot(E11,S11,'black',label='CPFEM')


    plt.xlabel('Strain')
    plt.ylabel('Stress')
    plt.title('Simulation Results')
    plt.legend()

    plt.tight_layout()
    plt.show()
    
plot_results(output_file)