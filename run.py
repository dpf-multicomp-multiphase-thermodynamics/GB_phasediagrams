import os
import shutil
import numpy as np
import subprocess as spb

def change_cpp_file(comp1):
    lines = open('TernaryPhaseDiagramGenerator.cpp', 'r').readlines()
    lines[244] = 'double rho1 = {}; // density value to perform the study\n'.format(comp1)
    lines[248] = 'double deltafactor = 21*step_size; // threshold value for adjacency matrix calculation (for phase numbers)\n'
    out = open('TernaryPhaseDiagramGenerator.cpp', 'w')
    out.writelines(lines)
    out.close()

variationX1 = [1.0, 0.95, 0.90]

for A in variationX1:
    A = round(A, 2)
    new_folder_comp1 = "rho_{:.2f}".format(A)
    if os.path.exists(new_folder_comp1) and os.path.isdir(new_folder_comp1):
        shutil.rmtree(new_folder_comp1)
    os.mkdir(new_folder_comp1)

    change_cpp_file(A)

    shutil.copy('TernaryPhaseDiagramGenerator.cpp', new_folder_comp1)
    shutil.copy('General.h', new_folder_comp1)
    shutil.copy('PhaseDiagramGenerator.py', new_folder_comp1)
    shutil.copy('qconvex.exe', new_folder_comp1)
    shutil.copy('TCFE10_MOBFE5_FeNiCr_FCC_A1_723K_N1000.dat', new_folder_comp1)

    os.chdir(new_folder_comp1)

    # compile C++
    spb.call('g++ TernaryPhaseDiagramGenerator.cpp -o TernaryPhaseDiagramGenerator.exe', shell=True)
    spb.call('start /B TernaryPhaseDiagramGenerator.exe', shell=True)  # run in background

    os.chdir('..')  # return to the original directory
