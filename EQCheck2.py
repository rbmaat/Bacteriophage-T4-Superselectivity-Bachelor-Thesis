# -*- coding: utf-8 -*-
"""
Created on Mon Jan  6 14:31:06 2025

@author: RBMaa
"""
import math
import copy
import numpy as np
from itertools import permutations



Arms=1
dim=3
eenum=0

nab=[[0,1,1]]
grab=[]
hab=[]
hab2=[]

jab=[j for i in nab for j in i]

def numberfinder(foundhere):
    for bb in range(len(jab)):
        if jab[bb]==foundhere:
            hab.append(bb)
        elif bb!=eenum:
            hab2.append(bb)

numberfinder(0)
print(str(hab)+" 0 index")
print(jab)
if len(hab)!=dim*Arms:
    [grab.append(cc+1) for cc in range(Arms*dim-(1+len(hab)))]


def repeaters(grab):
    ah2=[]
    man=[]
    maxtracker=[]
    ordertracker=[]

    [ah2.append(list(ss)) for ss in list(permutations(grab, Arms*dim-(1+len(hab))))]
    print(str(ah2)+" ah2")
    
    for dd in ah2:
        vv=[]
        [vv.append(0) for mn in range(len(jab))]
        for zz in range(len(hab2)):
            vv[hab2[zz]]=dd[zz]
            print(str(vv[zz])+" dd[zz]")
        vv[eenum]=0
        for ii in (hab):
            vv[ii]=-1
        ordertracker.append(vv)
        maxtracker.append((max(vv)))
        print(vv)
        print(str(maxtracker)+" track")
        aha=list(np.array_split(vv, Arms))
        man.append(aha)
    
    return man
    #print(list(permutations(grab, 4)))

print(repeaters(grab))

            
for ii in repeaters(grab):
    print("hey")
    print(ii)
