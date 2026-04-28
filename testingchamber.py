# -*- coding: utf-8 -*-
"""
Created on Mon Nov  4 02:53:57 2024

@author: RBMaa
"""
import numpy as np
import copy
import math
import sys

Lowvalue=[3e-9, 1e-4, 2e-4]
Highvalue=[4e-8, 1e-3, 2e-3]

KOnSol=Highvalue[0]
KOnSurf1=Highvalue[1]*50
KOnSurf2=Highvalue[2]*50
Arms=3
dim=3
A=65
B=66

interacting=1 #establishes whether fingers have interacting effects on each other
coop=1 # cooperative or competitive binding

fingerdict={0:1,1:1,2:2} #How many types of receptors can finger bind to

options=sum(fingerdict.values())

fingervals={0:{1:{KOnSurf1:Arms}}, 1:{1:{KOnSurf2:Arms}}, 2:{1:{KOnSurf1:Arms}, 2:{KOnSurf2:Arms}}} #What are the binding values of each receptor of each finger
receptvals={0:{1: A},1:{1: B},2:{1: A, 2:B}} #What receptor is being bound (chr(65)=A)
Totalfings={KOnSurf1:Arms, KOnSurf2: Arms} #How many fingers are attributed to a value
Boundfings={KOnSurf1:[0,2], KOnSurf2:[1,2]} #Which receptor fingers in each arm has that value?
fingerSolVal={0:{1:KOnSol}, 1:{1:KOnSol}, 2:{1:KOnSol, 2:KOnSol}} #Like fingervals but when in solution

receptcounter=len(set(Totalfings.keys()))

def NanostarFingerReceptor(Arms, dim):  
    arr=[]
    arr2=[]

    num=""
    egg=""

    lost=[]
    lyst=[]

    for i in range (Arms):
        for ii in range(dim):
            arr.append(0)
        arr2.append(arr)
        arr=[]
    
    a=arr2
    alist=[copy.deepcopy(a)]
    layer=np.zeros(2, dtype=int)
    
    ###Permutation generator"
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

    #print but not permutation
    print("""// Whitespace at the end of line (especially change in reactants) causes strange behaviour// Make sure to remove all whitespace!!!
nanostar 4 arms model
> Species, species dimension and diffuion constants
// On membrane""")
    for ii in range(receptcounter):
        print("recept"+chr(ii+65)+"		2       0")
    
    #print all the permutations (this is stupid and looks redundant)
    for jj in range(len(alist)):
        #print(alist[jj])
        for jjj in alist[jj]:
            for kk in jjj:
                egg+=str(kk)
            lyst.append(egg)
            egg=""            
        lest=";".join([str(element) for element in lyst])
        
        if jj!=0:
            print("n"+str(lest)+"	2       0")
        else:
            empty=str(lest)
            
        lyst=[]
    
    #print continuation
    print("// In solution")
    print("n"+empty+" 	3	0")
    for ii in range(receptcounter):
        print("receptor"+chr(97+ii)+"_tot	3	0")
    print("""nanostars_tot	3	0
coverage 	3	0
> Reactions and rate""")
    
    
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
        
        #concatenator
        for ii in range(len(arr4)):
    
            for i in arr4[ii]:
                for iii in i:
                    num+=str(iii)
                lost.append(num)
                num=""
            last=";".join([str(element) for element in lost])
            #print(alist[jj])
    
            
            if arrbinding[ii]==0:
                print("// binding arm with type "+chr(int(receptortype[ii])+65))
                print("binding n"+str(lest))
                Zerocounted=[]
                Zerocounted=[g for h in alist[jj] for g in h]
                if Zerocounted.count(0)!=Arms*dim: #sum(alist[jj][math.floor(ii/options)])!=0
                    tempattach2=[]
                    interarm2=[]
                    for nn in Boundfings[list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0]]: #KOnSurf
                        tempattach1=[]
                        for yy in alist[jj]: #iterates over the arms of a sequence                       
                            if yy[nn] not in receptvals[nn]:
                                tempattach1.append(0)
                            elif receptvals[nn][yy[nn]]==receptvals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]]:
                                tempattach1.append(1)
                            else:
                                tempattach1.append(0)
                                
                    #Use for interacting fingers     
                    if interacting==True:
                        for nn in range(dim):
                            interarm1=[]
                            for yy in range(len(alist[jj])):
                                
                                
                                if alist[jj][yy][nn]!=0:
                                    if yy==armtype[ii]:
                                        interarm1.append(list(fingervals[nn][alist[jj][yy][nn]].keys())[0])
                                        
                                    else:
                                        interarm1.append(0.5*float(list(fingervals[nn][alist[jj][yy][nn]].keys())[0]))

                            interarm2.append(sum(interarm1))

                            
                                    
                                    
                            tempattach2.append(sum(tempattach1))
                    
                    
                    print("n"+str(lest)+" -1 recept"+chr(receptvals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+" -1 n"+str(last)+" 1")
                    
                    if interacting==True: 
                        if coop==1:
                            if alist[jj][armtype[ii]].count(0)!=dim:
                                print(float(list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])+sum(interarm2))
                            else:

                                print(((float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/2)+sum(interarm2))

                        else:
                            if alist[jj][armtype[ii]].count(0)!=dim:
                                print(float(list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])*(float(list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/(float(list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])+sum(interarm2))))
                            else:
                                print(((float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/2)*(((float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/2)/(((float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/2)+sum(interarm2))))
                                
                    #print((list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])*(((Totalfings[list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0]]))-sum(tempattach2))) # original iteration value
                    
                    else:
                        if alist[jj][armtype[ii]].count(0)!=dim:
                            print(list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0]) #New values due to lack of iterations
                        else:
                            print((float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/2)
                else:
                    tempattach1=[]
                    tempattach2=[]
                    interarm2=[]
                    for nn in Boundfings[list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0]]: #KOnSurf
                        tempattach1=[]
                        for yy in alist[jj]:
                            if yy[nn] not in receptvals[nn]:
                                tempattach1.append(0)
                            elif receptvals[nn][yy[nn]]==receptvals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]]:
                                tempattach1.append(1)
                            else:
                                tempattach1.append(0) 
                             
                    #Use for interacting fingers
                    if interacting==True:
                        for nn in range(dim):
                            for yy in range(len(alist[jj])):
                                interarm1=[]
                                if alist[jj][armtype[ii]][receptortype[ii]]!=0:
                                    if yy==armtype[ii]:
                                        
                                        interarm1.append(fingerSolVal[nn][alist[jj][armtype[ii]][nn]])
                                        
                                    else:
                                        interarm1.append(0.5*float(fingerSolVal[nn][alist[jj][armtype[ii]][nn]]))
                            interarm2.append(sum(interarm1))
                            
                            tempattach2.append(copy.deepcopy(sum(tempattach1)))
                          
                       
                    print("n"+str(lest)+" -1 recept"+chr(receptvals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+" -1 n"+str(last)+" 1 coverage 1")
                    
                    if sum(sum(alist[jj], []))==0: #we make it if because while not exclusive, interactions can't happen if nothing else is bound  
                        print(float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]]))
                    
                    elif interacting==False:
                        
                        print((float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/2)
                    else:
                        if coop==1:
                            print(((float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/2)+sum(interarm2))
                        else:
                            print(((float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/2)*(((float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/2)/(((float(fingerSolVal[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]])+list(fingervals[receptortype[ii]][arr4[ii][armtype[ii]][receptortype[ii]]].keys())[0])/2)+sum(interarm2))))
                            
                    
            else:
                print("// unbinding arm with type "+chr(int(receptortype[ii])+65))
                print("unbinding n"+str(lest))
                Zerocounted=[]
                Zerocounted=[g for h in alist[jj] for g in h]
                if (alist[jj][math.floor(ii/options)]).count(0)>=len(alist[jj][math.floor(ii/options)])-1 and Zerocounted.count(0)==(Arms*dim)-1:
                    tempattach2=[]
                    for nn in Boundfings[list(fingervals[receptortype[ii]][alist[jj][armtype[ii]][receptortype[ii]]].keys())[0]]: #KOnSurf3
                        tempattach1=[]
                        for yy in alist[jj]:
                            if yy[nn] not in receptvals[nn]:
                                tempattach1.append(0)
                            elif receptvals[nn][yy[nn]]==receptvals[receptortype[ii]][alist[jj][armtype[ii]][receptortype[ii]]]:
                                tempattach1.append(1)
                            else:
                                tempattach1.append(0)
                        tempattach2.append(copy.deepcopy(sum(tempattach1)))
                    
                    print("n"+str(lest)+" -1 coverage -1 recept"+chr(receptvals[receptortype[ii]][alist[jj][armtype[ii]][receptortype[ii]]])+" 1 n"+str(last)+" 1")
                    #print(sum(tempattach2))
                    print("1") #New values due to lack of iterations
                else:
                    tempattach2=[]
                    for nn in Boundfings[list(fingervals[receptortype[ii]][alist[jj][armtype[ii]][receptortype[ii]]].keys())[0]]: #KOnSurf4
                        tempattach1=[]
                        for yy in alist[jj]:
                            if yy[nn] not in receptvals[nn]:
                                tempattach1.append(0)
                            elif receptvals[nn][yy[nn]]==receptvals[receptortype[ii]][alist[jj][armtype[ii]][receptortype[ii]]]:
                                tempattach1.append(1)
                            else:
                                tempattach1.append(0)
                        tempattach2.append(copy.deepcopy(sum(tempattach1)))
                    print("n"+str(lest)+" -1 recept"+chr(receptvals[receptortype[ii]][alist[jj][armtype[ii]][receptortype[ii]]])+" 1 n"+str(last)+" 1")
                    #print(sum(tempattach2))
                    print("1") #New values due to lack of iterations
            #print("n"+str(last))
            
            lost=[]
            lyst=[]
        
Implement=NanostarFingerReceptor(Arms, dim)

with open("Nanostar_fingers0.txt", "w") as file:
    original_stdout = sys.stdout  # Save the original stdout
    sys.stdout = file  # Redirect stdout to the file
    
    try:
        NanostarFingerReceptor(Arms, dim) # Run the function, its prints will go to the file
    finally:
        sys.stdout = original_stdout  # Reset stdout back to the console

print("Nanostar_fingers0.txt")
