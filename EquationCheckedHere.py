# -*- coding: utf-8 -*-
"""
Created on Mon Jan  6 14:47:31 2025

@author: RBMaa
"""

import numpy as np
import copy
import math
import sys
from functools import reduce
from operator import mul
from itertools import permutations

Lowvalue=[3e-9, 1e-4, 2e-4]
Highvalue=[4e-8, 1e-3, 2e-3]

NR=[]
N0=1000000
up=6
low=0
valrange=up-low
NRrange=25

for ii in range(NRrange):
    NR.append(10**(((valrange*ii)/24)+low))

KOnSol=Highvalue[0]
KOnSurf1=Highvalue[1]*0.1
KOnSurf2=Highvalue[2]*1
Arms=2
dim=2
 
eenumNoRepeat=0 #only do this if 2:2 in fingerdict
plotdot="o"

fah1="KOn1=KOn2=0.05"
fah2="KOn1=0.05, KOn2=0.1"
legendarray=[fah2]

A=65
B=66

interacting=1 #establishes whether fingers have interacting effects on each other
coop=0                          # cooperative or competitive binding
ArmDivision=2
ArmWeight=1

fingerdict={0:1,1:1, 2:eenumNoRepeat+1} #How many types of receptors can finger bind to

options=sum(fingerdict.values())

fingervals={0:{1:{KOnSurf1:Arms}}, 1:{1:{KOnSurf2:Arms}}, 2:{1:{KOnSurf1:Arms}, 2:{KOnSurf2:Arms}}} #What are the binding values of each receptor of each finger
receptvals={0:{1: A},1:{1: A},2:{1: A, 2:B}} #What receptor is being bound (chr(65)=A)
Totalfings={KOnSurf1:Arms, KOnSurf2: Arms} #How many fingers are attributed to a value
Boundfings={KOnSurf1:[0,2], KOnSurf2:[1,2]} #Which receptor fingers in each arm has that value?
fingerSolVal={0:{1:KOnSol}, 1:{1:KOnSol}, 2:{1:KOnSol, 2:KOnSol}} #Like fingervals but when in solution

receptcounter=len(set(Totalfings.keys()))

arr=[]
arr2=[]

num=""
egg=""

lost=[]
lyst=[]
grumbus=[]
bigsum=[]
boundsumtotal=[]
boundsumarray=[]

def iterator(ia, ordertracker, ee, eenum):
    
    #interarm4=[] #for absolute values of 
    #interarm5=[] #for aa
    for bb in range(maxtracker[ia]): #goes over the fingers that bind in a given permutation (REMEMBER THE [IA])
        interarm=[]
        if coop==1:
            for hh in range(len(interarm4)):

                #print(interarm2[ordertracker[0].index(0)])

                if interarm5[ordertracker[ia].index(hh)]==interarm5[ordertracker[ia].index(bb+1)]:
                    interarm.append(interarm2[ordertracker[ia].index(bb)])
                    
                else:
                    interarm.append((interarm2[ordertracker[ia].index(bb)])/2)
            grumbus.append(interarm3[ordertracker[ia].index(bb+1)]+sum(interarm))
            interarm4.append(interarm2[ordertracker[ia].index(bb+1)])

        else:
            
            for hh in range(len(interarm4)):
                if interarm5[ordertracker[ia].index(hh)]==interarm5[ordertracker[ia].index(bb+1)]:
                    interarm.append(interarm2[ordertracker[ia].index(bb)])
                else:
                    interarm.append((interarm2[ordertracker[ia].index(bb)])/2)
            grumbus.append(interarm3[ordertracker[ia].index(bb+1)]*(interarm3[ordertracker[ia].index(bb+1)]/(interarm3[ordertracker[ia].index(bb+1)]+sum(interarm))))
            
            interarm4.append(interarm2[ordertracker[ia].index(bb+1)])
            

for i in range (Arms):
    for ii in range(dim):
        arr.append(0)
    arr2.append(arr)
    arr=[]

a=arr2
alist=[copy.deepcopy(a)]

layer=np.zeros(2, dtype=int)
layer2=np.zeros(1, dtype=int)

###Permutation generator
while layer[1]<len(a):
    while layer[0]<len(a[layer[1]]) and sum(a[layer[1]])<sum(fingerdict.values()):
        if a[layer[1]][layer[0]]==fingerdict[layer[0]]: 
            a[layer[1]][layer[0]]=0
            layer[0]+=1

        else:
            a[layer[1]][layer[0]]+=1
            layer[0]=0
            layer[1]=0

            alist.append(copy.deepcopy(a))

    a[layer[1]]=list(np.zeros(len(a[layer[1]]), dtype=int))
    layer[1]+=1
    layer[0]=0 

#print(str(alist)+" alist")

for NRnum in NR:    
    #binding and unbinding generator
    for jj in range(len(alist)):
        arr3=[]
        arr4=[]
        arrbinding=[]
        receptortype=[]
        armtype=[]
        for jjj in alist[jj]:
            for kk in jjj:
                egg+=str(kk)
            lyst.append(egg)
            egg=""
                
        lest=";".join([str(element) for element in lyst])
       
        for iii in range(Arms):
            for iv in range(dim):
                for v in range(2):
                    if alist[jj][iii][iv]==0 and v==0: #change!=1 to ==0
                        for mm in range (fingerdict[iv]):
                            arr3=copy.deepcopy(alist[jj])
                            arr3[iii][iv]= mm+1 
                            arr4.append(arr3)
                            
                            arrbinding.append(v)
                            receptortype.append(iv)
                            armtype.append(iii)
    
    
                    elif alist[jj][iii][iv]!=0 and v==1:
                        for mm in range (fingerdict[iv]):
                            arr3=copy.deepcopy(alist[jj])
                            arr3[iii][iv]=0
                            arr4.append(arr3)
                            
                            arrbinding.append(v)
                            receptortype.append(iv)
                            armtype.append(iii)
    
        #print(str(alist[jj])+" what")
        
        eenum=0
        lasteenum=False
        for ee in arr4: #arr4 is a list of all the possible unbinding and binding
            #print(str(math.factorial((Arms*dim)-sum(ee,[]).count(0)))+" sum")
            #print(str(alist[jj])+" what")
            #print(str(ee)+" ee")
            
            ordertracker=[]
            maxtracker=[]
            
            grab=[]
            hab=[]
            hab2=[]

            jab=[j for i in ee for j in i]

            def numberfinder(foundhere):
                for bb in range(len(jab)):
                    if jab[bb]==foundhere:
                        hab.append(bb)
                    elif bb!=eenum:
                        hab2.append(bb)

            numberfinder(0)

            [grab.append(cc+1) for cc in range(Arms*dim-(1+len(hab)))]

    
            def repeaters(grab):
                ah2=[]
                man=[]
                
                if len(hab)!=dim*Arms:
                    [ah2.append(list(ss)) for ss in list(permutations(grab, Arms*dim-(1+len(hab))))]
                
                for dd in ah2:
                    vv=[]
                    [vv.append(0) for mn in range(len(jab))]
                    #if alist[jj]==[[1, 0, 2], [0, 0, 0]]:
                        #print(alist[jj])
                        #print(ee)
                        #print(str(hab)+" hab")
                        #print(str(dim+(dim*math.floor(eenum/dim)))+" something")
                        #print(str(eenum)+" eenum")

                        #print("")
                    if eenum not in hab: #-(math.floor(eenum/dim)*dim)
                        for zz in range(len(hab2)):
                            #print(str(ah2)+" ahaha2")
                            #print(hab)
                            
                            #print(str(dd)+" dd")
                            vv[hab2[zz]]=dd[zz]                      
                            
                    vv[eenum]=0
                    for ii in (hab):
                        vv[ii]=-1
                    ordertracker.append(vv)
                    maxtracker.append((max(vv)))
                    aha=list(np.array_split(vv, Arms))
                    man.append(aha)
                #print(str(eenum)+" eenum")#eenum no longer works for 2
                #print(str(man)+" man")
                return man
                #print(list(permutations(grab, 4)))
            #print(ee)

            repeatcopy=copy.deepcopy(repeaters(grab))
            #print(str(repeatcopy)+" repeat")
            for ia in range(len(repeatcopy)): #used to iterate binding order
                stopit=False
                interarm2=[]
                interarm3=[]
                interarm4=[]
                interarm5=[]
                #print(str(len(repeatcopy))+" len "+str(ia)+" "+str(repeatcopy))
                for aa in range(len(ee)): #go over the arms in aa
                    for ff in range(dim): #just goes through all the fings 
                        
                        if ee[aa][ff]!=0:
                            
                            
                            if aa==math.floor(eenum/dim):   
                                 
                                if eenum==ff+(dim*aa):
                                    grumbus.append(KOnSol)
                                    ffstorage=ff
                                    
                                    if interacting==True: #for interacting
                                        interarm5.append(aa)
                                        interarm4.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0])#interarm2 but elements get filled in as order goes along
                                        interarm2.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0])
                                        interarm3.append(KOnSol)
                                    
                                    #print(str(grumbus)+" Sol "+str(ff)+" "+str(ee)+" "+str(aa))
                                else:
                                    
                                    if interacting==True:
                                        interarm5.append(aa)
                                        interarm2.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0])
                                        interarm3.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0])
                                    #print(str(grumbus)+" grumbus "+str(ff)+" "+str(ee)+" "+str(aa))
                                    else:
                                        grumbus.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0])
                                    
                            else: #for arms other than the one that had just bound
                                #print(str(eenum)+" eenum")    
                                
                                if repeatcopy[ia][aa][ff]==max(repeatcopy[ia][aa]) and repeatcopy[ia][aa][ff]!=-1:
                                    
                                    if interacting==True:
                                        interarm5.append(aa)
                                        interarm2.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0]) #used for calculating interarm sum
                                        interarm3.append((KOnSol+(ArmWeight*list((fingervals[ff][(ee[aa][ff])]).keys())[0]))/ArmDivision)#used for current value in interacting
                                    else:
                                        grumbus.append((KOnSol+(ArmWeight*list((fingervals[ff][(ee[aa][ff])]).keys())[0])/ArmDivision))
                                    #print(str(grumbus)+" interarm "+str(ff)+" "+str(ee)+" "+str(aa)) 
    
                                else:
                                    if interacting==True: 
                                        interarm5.append(aa)
                                        interarm2.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0])
                                        interarm3.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0])
                                    else:
                                        grumbus.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0])
                                    #print(str(grumbus)+" grumbus "+str(ff)+" "+str(ee)+" "+str(aa))
                                    
                        elif ee[aa][ff]==0 and alist[jj][aa][ff]!=0:
                            #print(ee[aa][ff])
                            #print(alist[jj][aa][ff])
                            #print("worked4")
                            stopit=True
                            grumbus=[]
                            break
                        
                        elif interacting==1:
                            interarm5.append(-1)
                            interarm2.append(0)
                            interarm3.append(0)
                    
                    if stopit==True:
                        break
                
                #print(str(grumbus)+" grumbus")
                grambus=0
                if grumbus!=[]:
                    if interacting==True:
                        iterator(ia,ordertracker, ee, eenum)
                    grambus=reduce(mul, grumbus)
                grumbus=[]
                
                #if grambus==2.0000016000000002e-09:
                 #   print(str(eenum)+" eenum")
                  #  print(str(alist[jj])+" alist")
                   # print(str(ee)+" ee")
                    #print("")
                
                if grambus!=0:
                    bigsum.append((grambus*(NRnum**(((Arms*dim)-sum(ee,[]).count(0)))))/(math.factorial((Arms*dim)-sum(ee,[]).count(0))))

                #print(str(bigsum)+" bigsum")
                
                
                #print("y y")        
            #print(str(eenumchecker)+" eenumchecked")
            #print(str(eenum)+" eenumber")
            
            if (lasteenum==True or eenum+1!=dim+(dim*math.floor(eenum/dim))) or eenumNoRepeat==0: #ee[math.floor(eenum/dim)][ffstorage]==2
                #print('yes')
                eenum+=1 
                lasteenum=False
            #print(str(eenum)+" eenumber2")
            else:
                lasteenum=True
                

        lost=[]
        lyst=[] 
    #print(bigsum)
    #print(str(len(bigsum))+" gragas")
    boundsumtotal.append((N0*sum(bigsum))/(1+sum(bigsum)))
    
    
    bigsum=[]
        
        
        
    #print(str(boundsumtotal)+" hahahaha")
    boundsumarray.append(boundsumtotal)
    boundsumtotal=[]

print("")


print(boundsumarray)

selectivityp1=[]
NRlog=[]
selectivity=[]

for ii in range(len(boundsumarray)):
    selectivityp1.append(np.log(boundsumarray[ii]))
    NRlog.append(np.log(NR[ii]))

for ii in range(len(selectivityp1)-1):
    selectivity.append((float(selectivityp1[ii+1]-selectivityp1[ii]))/(float(NRlog[ii+1]-NRlog[ii])))

print("")
print(selectivity)


from matplotlib import pyplot as plt

xaxis=[]

for ii in range(NRrange):    
    xaxis.append((10**(((valrange*(ii))/24)+low)))

boundderivative=selectivity

aArms=""
Ddim=""
if Arms>1:
    aArms="s"
if dim>1:
    Ddim="s"
if interacting:
    if coop==1:
        acting="Cooperative"
    else:
        acting="Competitive"
else:
    acting=0
title=str(Arms)+" Arm"+str(aArms)+", "+str(dim)+" Finger"+str(Ddim)+", "+str(acting)+" Interactions"
plt.title(title)

plt.xlabel("Receptor Concentration (NR)")
plt.ylabel("Selectivity (α)")
plt.xscale("log")
plt.plot(xaxis[1:], boundderivative, plotdot)
plt.legend(legendarray) 

print(str(max(boundderivative))+" max")