# -*- coding: utf-8 -*-
"""
Created on Mon Oct 21 15:27:15 2024

@author: RBMaa
"""
import sys

Arm1=4
Arm2=4
process="binding"
num=0
KOnSol=4e-8
KOnSurf=1e-3

def NanostarandFinger(num):
    print("""// Whitespace at the end of line (especially change in reactants) causes strange behaviour// Make sure to remove all whitespace!!!
nanostar 4 arms model
> Species, species dimension and diffuion constants
// On membrane
receptA         2       0
receptB         2       0
n10		2	0
n20		2	0
n30		2	0
n01		2	0
n02		2	0
n03		2	0
n11		2	0
n21  	2	0
n31		2	0
n12		2	0
n22		2	0
n32		2	0
n13		2	0
n23		2	0
n33		2	0
// In solution
n000		3	0
receptora_tot	3	0
receptorb_tot	3	0
nanostars_tot	3	0
coverage 	3	0
> Reactions and rate""")
    for i in range (Arm1):
        for ii in range(Arm2):
            for iv in range(2):
                if num%2==0:
                    process="binding"
                else:
                    process="unbinding"
                if ((process=="binding" and i+ii!=6) or (process=="unbinding" and i+ii!=0)):
                    if process=="binding":
                        if i!=3:
                            print("// binding arm with type A")
                            print(process+" n"+str(i)+str(ii))
                            if i==0:
                                print("n"+str(i)+str(ii)+" -1 receptA -1 "+"n"+str(i+1)+str(ii)+" 1"+" coverage 1")
                                print(KOnSol)
                            else:
                                print("n"+str(i)+str(ii)+" -1 receptA -1 "+"n"+str(i+1)+str(ii)+" 1")
                                print(KOnSurf*((((Arm1-1)+(Arm2-1)))-(i+ii)))
                        if ii!=3:
                            print("// binding arm with type B")
                            print(process+" n"+str(i)+str(ii))
                            if ii==0:
                                print("n"+str(i)+str(ii)+" -1 receptB -1 "+"n"+str(i)+str(ii+1)+" 1"+" coverage 1")
                                print(KOnSol)
                            else:
                                print("n"+str(i)+str(ii)+" -1 receptB -1 "+"n"+str(i)+str(ii+1)+" 1")
                                print(KOnSurf*((((Arm1-1)+(Arm2-1)))-(i+ii)))
                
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

with open("Nanostar_fingers3.txt", "w") as file:
    original_stdout = sys.stdout  # Save the original stdout
    sys.stdout = file  # Redirect stdout to the file
    
    try:
        NanostarandFinger(0) # Run the function, its prints will go to the file
    finally:
        sys.stdout = original_stdout  # Reset stdout back to the console

print("Nanostar_fingers3.txt")
