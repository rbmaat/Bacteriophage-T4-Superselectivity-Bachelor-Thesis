# -*- coding: utf-8 -*-
"""
Created on Sat Nov  2 16:34:55 2024

@author: RBMaa
"""

import numpy as np
from matplotlib import pyplot as plt

receptors=2 #Don't forget to change this whenever appropriate

 
selectivity=[]
xaxis=[]
time=[]
yaxis=[]
boundderivative=[]

endarray=[]
boundratio2=[]

up=5
low=0 
valrange=up-low

timeline=5
    

for ii in range(25):
    boundratiotemp=[]
    text=r"C:\Users\RBMaa\source\repos\JZ group T4 E.coli bacteriophage\JZ group T4 E.coli bacteriophage\liza-multi-arm-nanostar-project-main\Data\3_arms_typeA_konsurf_e-5_components_in_cell_"+str(ii)+".dat"
    data=np.loadtxt(text)
    size=np.shape(data)
    time.append(data[-1,1])
    
    end=np.linspace(0, len(data[:,1])-1, timeline, endpoint=True, dtype=int)
    [boundratiotemp.append(sum(data[end[jj],2+receptors:-(3+receptors)])) for jj in range(len(end))]

    boundratio2.append(boundratiotemp) #gives all timesteps with cells being different indices
    
    boundratio=sum(data[-1,2+receptors:-(3+receptors)]) #4:67
        #print(str(data[-1,2+receptors:-(3+receptors)])+ " here")
        #print(str(boundratio)+" "+str(ii))
    conc=(10**(((valrange*ii)/24)+low))
    
    #yaxis.append(np.log(boundratio)) #include np.log later
    yaxis=np.log(boundratio2)
    #if ii==24:
     #   print(yaxis)
        #selectivity.append(np.log((data[-1,-1])/1e6)/np.log(conc))
    xaxis.append((conc))
        #print(boundratio) 

bound2=[]
for ii in range(timeline):
    #print(boundderivative)
    boundderivative=[]
    concderivative=[]
    jj=0
    while (jj+1<len(yaxis)):
        boundderivative.append(((yaxis[jj+1])-(yaxis[jj]))/(np.log(xaxis[jj+1])-np.log(xaxis[jj])))
        concderivative.append(np.log(xaxis[jj+1])-np.log(xaxis[jj]))
        jj+=1
    bound2.append(boundderivative)
    

#print(str(yaxis) + " heya")
#print("")
#print(str(np.log(xaxis)) + " yoyo")
#print(boundderivative)
legendarray=[]
axe=data[:,1]


for ii in end:
    legendarray.append(str(axe[ii])+" s")

plt.figure()
plt.title("Dynamic System")
plt.xscale("log")
plt.plot(xaxis[1:], boundderivative, "o")
plt.xlabel("Receptor Concentration (NR)")
plt.ylabel("Selectivity (α)")
plt.legend(legendarray) 

plt.grid()
plt.show()