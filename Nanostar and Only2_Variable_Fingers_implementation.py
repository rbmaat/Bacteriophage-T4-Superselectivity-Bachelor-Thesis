# -*- coding: utf-8 -*-
"""
Created on Mon Oct 21 15:27:15 2024

@author: RBMaa
"""
import sys

Arm1=3
Arm2=3
Arm3=3
process="binding"
num=0
KOnSol=4e-8
KOnSurf1=1e-3
KOnSurf2=2*KOnSurf1

def NanostarandFinger(num):
    print("""// Whitespace at the end of line (especially change in reactants) causes strange behaviour// Make sure to remove all whitespace!!!
nanostar 4 arms model
> Species, species dimension and diffuion constants
// On membrane
receptA         2       0
receptB         2       0
n100		2	0
n200        2	0
n010		2	0
n020        2	0
n001		2	0
n002        2	0
n110		2	0
n120        2	0
n101		2	0
n102        2	0
n210        2	0
n220		2	0
n011        2	0
n012		2	0
n021        2	0
n022        2	0
n201		2	0
n202        2	0
n111		2	0
n112        2	0
n121        2	0
n122		2	0
n211        2	0
n212		2	0
n221        2   0
n222        2	0

// In solution
n000		3	0
receptora_tot	3	0
receptorb_tot	3	0
nanostars_tot	3	0
coverage 	3	0
> Reactions and rate""")
    for i in range (Arm1):
        for ii in range(Arm2):
            for iii in range (Arm3):
                for iv in range(2):
                    if num%2==0:
                        process="binding"
                    else:
                        process="unbinding"
                    if ((process=="binding" and i+ii!=6) or (process=="unbinding" and i+ii!=0)):
                        if process=="binding":
                            if i!=2:
                                print("// binding arm with type A")
                                print(process+" n"+str(i)+str(ii))
                                if i==0:
                                    print("n"+str(i)+str(ii)+" -1 receptA -1 "+"n"+str(i+1)+str(ii)+" 1"+" coverage 1")
                                    print(KOnSol)
                                else:
                                    print("n"+str(i)+str(ii)+" -1 receptA -1 "+"n"+str(i+1)+str(ii)+" 1")
                                    print(KOnSurf1*(Arm1-(1+i))+KOnSurf2*(Arm2-(1+ii)))
                            if ii!=2:
                                print("// binding arm with type B")
                                print(process+" n"+str(i)+str(ii))
                                if ii==0:
                                    print("n"+str(i)+str(ii)+" -1 receptB -1 "+"n"+str(i)+str(ii+1)+" 1"+" coverage 1")
                                    print(KOnSol)
                                else:
                                    print("n"+str(i)+str(ii)+" -1 receptB -1 "+"n"+str(i)+str(ii+1)+" 1")
                                    print(KOnSurf1*(Arm1-(1+i))+KOnSurf2*(Arm2-(1+ii)))
                    
                        else:
                            if i!=0:
                                print("// unbinding arm with type A")
                                print(process+" n"+str(i)+str(ii))
                                if i==1:
                                    print("n"+str(i)+str(ii)+" -1 coverage -1 receptA 1 "+"n"+str(i-1)+str(ii)+" 1")
                                    print(i+ii)
                                else:        
                                    print("n"+str(i)+str(ii)+" -1 receptA 1 "+"n"+str(i-1)+str(ii)+" 1")
                                    print(i+ii)
                            if ii!=0:
                                print("// unbinding arm with type B")
                                print(process+" n"+str(i)+str(ii))
                                if ii==1:
                                    print("n"+str(i)+str(ii)+" -1 coverage -1 receptB 1 "+"n"+str(i)+str(ii-1)+" 1")
                                    print(i+ii)
                                else:
                                    print("n"+str(i)+str(ii)+" -1 receptB 1 "+"n"+str(i)+str(ii-1)+" 1")
                                    print(i+ii)
                
                        num+=1

result=NanostarandFinger(0)

with open("Nanostar_Var_fingers3.txt", "w") as file:
    original_stdout = sys.stdout  # Save the original stdout
    sys.stdout = file  # Redirect stdout to the file
    
    try:
        NanostarandFinger(0) # Run the function, its prints will go to the file
    finally:
        sys.stdout = original_stdout  # Reset stdout back to the console

print("Nanostar_Var_fingers3.txt")
