import importlib.metadata
import os
import sys

from art import tprint

get_about = """

COMPUTATIONAL FINITE ELEMENT ANALYSIS PROGRAM

Copyright © Antonio Vinicius G. Campos 2022-2026. Processo INPI BR512022001484-0   
        
This file is part of myfempy project.

myfempy is a python package based on finite element method to multiphysics analysis.
The code intended for educational and scientific purposes only, not recommended to commercial use.
The code is written by Antonio Vinicius Garcia Campos. The name myfempy is an acronym for MultiphYsics Finite Elements Module to PYthon.
The code is open source, if you use myfempy in your research, the developers would be grateful if you could cite this. 

A github repository, with the most up to date version of the code,      
can be found on [https://github.com/avgcampos/myfempy](https://github.com/avgcampos/myfempy).

You can help us by contributing with the main project, send us a mensage on
[https://github.com/avgcampos/myfempy/discussions](https://github.com/avgcampos/myfempy/discussions/10).

The myfempy project is published under the GPLv3, see the LICENSE on
[https://github.com/avgcampos/myfempy/blob/main/LICENSE](https://github.com/avgcampos/myfempy/blob/main/LICENSE).
																		
*Disclaimer*:

The authors reserve all rights but do not guarantee that the code is 
free from errors. Furthermore, the authors shall not be liable in any   
event caused by the use of the program.

*Example*:

from myfempy import newAnalysis, SteadyStateLinear

FEA = newAnalysis(SteadyStateLinear) 

FEA.Model(modeldata:dict) 

FEA.Physic(physicdata:dict) 

FEA.Solve(solverset:dict) 

FEA.PostProcess(postprocset:dict) 

"""


def get_version():
    try:
        __version__ = importlib.metadata.version("myfempy")
    except:
        __version__ = "dev"
    return __version__


def get_logo():
    print(
        "================================================================================="
    )
    tprint("             myfempy", font="ogre")
    print("version: ", get_version())
    print(
        "================================================================================="
    )


def newDir(file_dir):
    path = os.getcwd()
    if not os.path.exists(path + "/" + file_dir):
        os.makedirs(path + "/" + file_dir)
    path_user = str(path + "/" + file_dir)
    return path_user


def clear_console():
    if os.name == "posix":  # linux/mac
        _ = os.system("clear")
    else:  # windows
        _ = os.system("cls")


def loading_bar(pct):
    sys.stdout.write(
        "\r"
        + "|%-50s" % ("%" * int(pct * 0.5) + "|" + str(round(pct)) + "%")
    )
    sys.stdout.flush()


def print_console(sc):
    if sc == "mesh":
        print("\r[1 / 5]   G E N E R A T I N G   M O D E L")
    
    elif sc == "phy":
        print("\r[2 / 5]   P H Y S I C S ' S   L O A D I N G")
    
    elif sc == "algeqn":
        print("\r[3 / 5]   B U I L D I N G   A L G E B R A I C   E Q U A T I O N S")
    
    elif sc == "solve":

        print("\r[4 / 5]   S O L V I N G   FEM   S Y S T E M")
    
    elif sc == "post":
        print('\n')
        print("\r[5 / 5]   P O S T - P R O C E S S   C O M P U T I N G")
    
    elif sc == "thank":
        print(
            "\r***************        T H A N K   Y O U   F O R   U S E !        ***************"
        )
