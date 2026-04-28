# -*- coding: utf-8 -*-
"""
Created on Thu Dec 19 02:36:42 2024

@author: RBMaa
"""

import numpy as np
import copy
import math
import sys
from itertools import permutations
from functools import reduce
from operator import mul

Lowvalue=[3e-9, 1e-4, 2e-4]
Highvalue=[4e-8, 1e-3, 2e-3]

NR=[]
N0=1000000
up=6
low=2
valrange=up-low

for ii in range(1):
    NR.append(10**(((valrange*ii)/24)+low))

KOnSol=Highvalue[0]
KOnSurf1=Highvalue[1]*50
KOnSurf2=Highvalue[1]*50
Arms=2 
dim=2
A=65
B=66

interacting=0 #establishes whether fingers have interacting effects on each other
coop=0 # cooperative or competitive binding

fingerdict={0:1,1:1, 2:1} #How many types of receptors can finger bind to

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

for i in range (Arms):
    for ii in range(dim):
        arr.append(0)
    arr2.append(arr)
    arr=[]

a=arr2
alist=[copy.deepcopy(a)]
alist2=[copy.deepcopy(a)]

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

atwo=[]

for ii in range(Arms):
    atwo.append(0)

#use for funny interarm support thingy (alist2)
while layer2[0]<Arms:
    if atwo[layer2[0]]==dim:  
        atwo[layer2[0]]=0
        layer2[0]+=1

    else:
        atwo[layer2[0]]+=1
        layer2[0]=0        

        alist2.append(copy.deepcopy(atwo))

del alist2[0][0]
alist2[0]=atwo


print(str(alist2)+" alist2")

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
        for ee in arr4: #arr4 is a list of all the possible unbinding and binding
            print(str(alist[jj])+" what")
            print(str(ee)+" ee")
            iadict={}
            iadict2=[]
            
            iacounter=0
            
            iarm=copy.deepcopy(alist2)
            dimspace=[]
            
            [dimspace.append(dim-(ee[nn].count(0))) for nn in range(len(ee))]
            print(dimspace)
            dimspace.pop(math.floor(eenum/dim))
            [dimspace.remove(0) for nn in range(dimspace.count(0))]
            
            if dimspace!=[]: 
                dimcount=reduce(mul, dimspace)
            else:
                dimcount=1
            
            for ia in iarm: #used to iterate over interarms
                stopit=False
                iadictstopper=0 #takes item out of dict if it does not go through
                
                ia=list(np.array(ia)-1)

                print(str(ia)+" ia")
                for aa in range(len(ee)): #go over the arms in aa
                	
                    if aa==math.floor(eenum/dim):

                        IAhere=copy.deepcopy(ee)
                        list(IAhere).pop(aa)
                        #IAhere.append(aa)
                        tuple(IAhere)
                        iadict.setdefault(tuple(ee[aa]),[]) 

                        print(str(iadict2)+" iadict2")
                        print(iadict2.count([ee[aa],[IAhere]]))
                        if IAhere not in iadict.get(tuple(ee[aa])) and Arms!=1: 
                            iadict[tuple(ee[aa])].append(IAhere)
                            iadict2.append([ee[aa],[IAhere]])
                            iadictstopper=1
                           #dim-ee[aa].count(0) 
                           
                        elif Arms!=1 and iadict2.count([ee[aa],[IAhere]])>=dimcount: #change conditions to work dim>1
                            #print(iadict)
                            print("worked1")
                            stopit=True
                            grumbus=[]
                            if iadictstopper==1:
                                iadict.popitem()
                            break
                        
                        elif Arms!=1:
                            iadict2.append([ee[aa],[IAhere]])
                            print("more "+str(dimcount))
                            print(iadict2.count([ee[aa],[IAhere]]))
                            
                        
                        
                            
                    for ff in range(dim): #just goes through all the fings 
                        print(str(ee[aa][(ia[aa])])+" sum ia "+str((ia[aa])))
                        if ee[aa][ff]==0 and (ee[aa][(ia[aa])]!=0 or (ia[aa])!=-1) and aa!=math.floor(eenum/dim):
                            print("worked2")
                            stopit=True
                            grumbus=[]
                            break
                            
                        elif ee[aa][ff]!=0:
                            
                            if aa==math.floor(eenum/dim):
                                
                                if eenum==ff+(dim*aa):
                                    grumbus.append(KOnSol)
                                    print(str(grumbus)+" Sol "+str(ff)+" "+str(ee)+" "+str(aa))
                                else:
                                    grumbus.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0])
                                    print(str(grumbus)+" grumbus "+str(ff)+" "+str(ee)+" "+str(aa))
                                    
                            else: #for arms other than the one that had just bound
                                #print(str(eenum)+" eenum")    
                                if (ia[aa]==-1): #stops it if finger exists but not in ia ; or ee[aa][ia[aa]]==0
                                    print("worked3")
                                    stopit=True
                                    grumbus=[]
                                    if iadictstopper==1:
                                        iadict.popitem()
                                    break

                                elif ia[aa]==ff:
                                    grumbus.append((KOnSol+list((fingervals[ff][(ee[aa][ff])]).keys())[0])/2)
                                    print(str(grumbus)+" interarm "+str(ff)+" "+str(ee)+" "+str(aa)) 
    
                                else:
                                    grumbus.append(list((fingervals[ff][(ee[aa][ff])]).keys())[0])
                                    print(str(grumbus)+" grumbus "+str(ff)+" "+str(ee)+" "+str(aa))
                                    
                        if ee[aa][ff]==0 and alist[jj][aa][ff]!=0:
                            print("worked4")
                            stopit=True
                            grumbus=[]
                            if iadictstopper==1:
                                iadict.popitem()
                            break
                    
                    if stopit==True:
                        break
                
                grambus=0
                if grumbus!=[]:
                    grambus=reduce(mul, grumbus)
                grumbus=[]
                
               
                print(str(grambus)+" grambus")
                
                if grambus!=0:
                    bigsum.append(grambus*(NRnum**(((Arms*dim)-sum(ee,[]).count(0)))))

                #print(str(bigsum)+" bigsum")
                
                if Arms==1: #prevents redundant repeats when 1 arm
                    break
                print("y y")        
            
            eenum+=1 

        lost=[]
        lyst=[] 
    print(bigsum)
    boundsumtotal.append((N0*sum(bigsum))/(1+sum(bigsum)))
        
    bigsum=[]
        
        
        
    print(str(boundsumtotal)+" hahahaha")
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






