def ABC_Op(IND, Max_Ess_Ind, E_list, file):
    #import needed tools and libraries
    import re
    from itertools import combinations
    from sympy.combinatorics import Permutation
    import copy
    import numpy as np
    from scipy.linalg import lu
    import matplotlib.pyplot as plt
    import scipy.sparse as sparse


#####################################################################################################################
    #read in file. Generate list of cohomology generators.
    L = []
    f = open(file, "r") 
    for line in f:
        L.append(line.rstrip().strip("[ ]").strip(" ' ' "))
        gen = str(L).split(",")

    string_list =[]
    #Generate list of essential cohomology indices.
    for i in range(Max_Ess_Ind):
        string_list.append(str(i+1))
######################################################################################################################       
    #function to re-format Sage output for latex   
    def math_notation(s):
        s=s.replace('x','x^*_')
        return s 
    
    #function to re-format Sage output for computation   
    def pre_math(s):
        s = s.replace('*', '')
        s = re.sub(r'(\d+)', r'{\1}', s) 
        return s 
#####################################################################################################################    
    #function for determining whether cohomology generator is a co-cycle
    def Q(s, E_list):
        QS=[]
        s_split = re.split(r'[+]', s.replace('-', '+-'))
        for j in E_list:
            e = '{' + str(j[0]) + str(j[1]) + '}'
            for k in s_split:
                if e in k:
                    QS.append(k.strip('[ ]').replace('x' + e, 'x'+ '{'+str(j[0]) + '}' + 'x'+ '{' + str(j[1]) + '}'))
        
        #Eliminates terms with repeated factors
        for i in range(len(QS)):
            for j in string_list:
                if QS[i].count('{' + str(j) + '}') > 1:
                    QS[i] = '0' 
                    
        #eliminates terms when indices match and the signs of terms are different            
        for a,b in combinations(QS, 2):
            a1 = sorted(a.replace('-','').replace(' ', '').split('x'))
            a1 = list(filter(None, a1))
            d1={}
            for i in range(len(a1)):
                d1[a1[i]] = i
            
            b1 = sorted(b.replace('-', '').replace(' ', '').split('x'))
            b1 = list(filter(None, b1))
            d2={}
            for i in range(len(b1)):
                d2[b1[i]] = i
            
            a2 = a.replace('-','').replace(' ','').split('x')
            a2 = list(filter(None, a2))
            a3 =[]
            for j in range(len(a2)):
                a3.append(d1[a2[j]])
            
            b2 = b.replace('-', '').replace(' ','').split('x')
            b2 = list(filter(None, b2))
            b3 =[]
            for j in range(len(b2)):
                b3.append(d2[b2[j]])
                
            a4 = Permutation(a3)
            b4 = Permutation(b3)
            
            if a1 == b1:
                if (a4.signature() != b4.signature()) and (a[0]==b[0]):
                    QS[QS.index(a)] = '0'
                    QS[QS.index(b)] = '0'
                    print(a4.signature(), b4.signature(), a, b)
                elif (a4.signature() == b4.signature()) and (a[0]!= b[0]):
                    QS[QS.index(a)] = '0'
                    QS[QS.index(b)] = '0'
                    print(a4.signature(), b4.signature(), a, b)
                else:
                    print(a4.signature(), b4.signature(), a, b)
                   
        if all(i == '0' for i in QS):
            return True
        else:
            return False, QS   
############################################################################################################################   

    #Finds essential cohomology generators and expresses them as A, B, and C operators
    #where applicable.
    A = ['x' + '{' + str(IND[0]) + '}']       
    B = ['x' + '{' +  str(IND[0]) + '}','x' + '{' + str(IND[1]) + str(IND[0]) + '}'] 
    C = ['x' + '{' + str(IND[1]) + '}',   'x' + '{' + str(IND[1]) + str(IND[0]) + '}']
    C21 = ['x' + '{' + str(IND[0]) + '}' , 'x' + '{' + str(IND[2]) + str(IND[1]) + '}']
    C22 = ['x' + '{' + str(IND[2]) + '}' , 'x' + '{' + str(IND[1]) + str(IND[0]) + '}'] 
    G = []
    pm = ['-']
    c = 0
    for i in gen:
        if all(sub in i for sub in string_list):
            c+=1
            i = pre_math(i)
            j = re.split(r'[+-]', i)
            if all(sub in k for k in j for sub in B):
                G.append(['B_' + '{' + str(IND[0]) + '}', i.strip('[ ]').replace(B[0],"").replace(B[1],""), i.strip('[ ]')])
            elif  all(sub in k for k in j for sub in C):
                G.append(['C_' + '{' + str(IND[0]) + '}', i.strip('[ ]').replace(C[1],""), i.strip('[ ]')])
            elif all(sub in k for k in j for sub in A):
                G.append(['A_' + '{' + str(IND[0]) + '}', i.strip('[ ]').replace(A[0] ,"").replace(A[0], ""), i.strip('[ ]')])    
            elif len(j) == 2 and any(sub in i for sub in pm):
                if any(sub in j[0] for sub in C21) and any(sub in j[1] for sub in C22):
                    j1 = j[0].replace(C21[0],'').replace(C21[1],'').strip('[ ]')
                    j11 = sorted(j1.split('x'))
                    j11 = list(filter(None, j11))
                    j2 = j[1].replace(C22[0],'').replace(C22[1],'').strip('[ ]')
                    j22 = sorted(j2.split('x'))
                    j22 = list(filter(None, j22))
                    if j11 == j22 and Q(j1, E_list):
                        G.append(['C_' + '{' + str(IND[0]) + '}' + 'A_' + '{' + str(IND[2]) + '}', j1, i.strip('[ ]') ])
            else: 
                G.append(['null', i.strip('[ ]')])

                

    #Generates array G = [ABC operator sequence, reduced generator, original generator, (optional) 'u' if generator not fully reduced]
    for count in range(1,len(IND)-1):
        A = ['x'+ '{' + str(IND[count]) + '}']   
        B = ['x' + '{' +  str(IND[count]) + '}' ,'x' + '{' + str(IND[count + 1]) + str(IND[count]) + '}'] 
        C = ['x' + '{' + str(IND[count + 1]) + '}' , 'x' + '{' + str(IND[count + 1]) + str(IND[count]) + '}']
        if len(IND) - count > 2: 
            C21 = ['x' + '{' + str(IND[count]) + '}' , 'x' + '{' + str(IND[count+2]) + str(IND[count+1]) + '}']
            C22 = ['x' + '{' + str(IND[count+ 2]) + '}' , 'x' + '{' + str(IND[count + 1]) + str(IND[count]) + '}']
        count2 = 0
        for i in G:
            if i[0] !='null':
                j = re.split(r'[+-]', i[1])
                if all(sub in k for k in j for sub in B):
                    G[count2] = [i[0] + 'B_' + '{' + str(IND[count]) + '}', i[1].strip('[ ]').replace(B[0],"").replace(B[1],""), i[2]]
                elif  all(sub in k for k in j for sub in C):
                    G[count2] = [i[0] +'C_' + '{' + str(IND[count]) + '}', i[1].strip('[ ]').replace(C[1],""), i[2]]
                elif all(sub in k for k in j for sub in A):
                    G[count2] = [i[0] + 'A_' + '{' + str(IND[count]) + '}', i[1].strip('[ ]').replace(A[0] ,""), i[2]] 
                elif len(IND) - count > 2 and len(j) == 2 and any(sub in i for sub in pm):
                    if any(sub in j[0] for sub in C21) and any(sub in j[1] for sub in C22):
                        j1 = j[0].replace(C21[0],'').replace(C21[1],'').strip('[ ]')
                        j11 = sorted(j1.split('x'))
                        j11 = list(filter(None, j11))
                        j2 = j[1].replace(C22[0],'').replace(C22[1],'').strip('[ ]')
                        j22 = sorted(j2.split('x'))
                        j22 = list(filter(None, j22))
                        if j11 == j22 and Q(j1, E_list):
                            G.append(['C_' + '{' + str(IND[count]) + '}' + 'A_' + '{' + str(IND[count + 2]) + '}', j1, i.strip('[ ]') ])
                else:
                    G[count2] = [i[0], i[1], i[2]]
            count2 += 1     
###################################################################################################################################            
    #Compiles a list of initial terms and their associated operator sequences        
    L = []
    for i in G:
        if i[0] != 'null':
            L.append(i[1])   
            
    L = list(set(L)) 
    D = {}
    for i in G:
        for j in L:
            if i[0] != 'null':
                if i[1] == j:
                    D.setdefault(j, []).append(i[0])   
##################################################################################################################################
    #prints latex-ready output for enumerate environment                
    for i in G:
        if i[0] != 'null':
            print('\item ' + '$' + math_notation(i[2].strip('[ ]')) + '=' + i[0] + '(' + math_notation(i[1].strip('[ ]') + ')' + '$'))
        else:
            print('\item' + '$' + math_notation(i[1].strip('[ ]')) + '=' + '$')
            
      
    for i in G:
        if i[0] != 'null':
            print(Q(i[2], E_list), G.index(i))
            
            
            
####################################################################################       
    V = ['1', '2', '3', '4', '5', '6', '7']
    E = ['12', '13', '14', '45', '56', '67']

    
    def DfMAT(V, E, n):
        
        #Generates bases for cochain complexes
        EV = E + V
        ChB = list(combinations(EV, n))
        ChB2 = list(combinations(EV,n + 1))
        
        #compiles bases for essential cochain complexes
        EsB = []
        EsB2 = []
        for i in ChB:
            if all(sub in str(i) for sub in V):
                EsB.append(sorted(i))
        for i in ChB2:
            if all(sub in str(i) for sub in V):
                EsB2.append(sorted(i))
        
        #implements differential and records signature of permuted basis element in last entry of list
        Df = [[] for i in EsB]
        count = 0
        for b in EsB:
            for j in E:
                k = copy.deepcopy(b)
                if j in b:
                    k.append(str((-1)**(k.index(j) % 2)))
                    k[k.index(j): k.index(j) + 1] = [j[0], j[1]]
                    Df[count].append(k)
            if not any(e in b for e in E):
                Df[count].append(['0'])
                    
            count += 1
        #eliminates terms with repeated factors after application of differential
        for i in range(len(Df)):
            for j in range(len(Df[i])):
                for v in V:
                    if Df[i][j][:-1].count(v) > 1:
                        Df[i][j] = ['0']
          
        
        #builds an array d[i][j] that stores the signature of the permutation
        #generated by permuting each resultant in lexicographic order
        d = [[] for i in Df]
        BDf = {}
        for i in range(len(EsB)):
            d[i]=[[] for j in Df[i]]
            DDdum = []
            for j in range(len(Df[i])):
                dd = {}
                DD = copy.deepcopy(Df[i][j][:-1])
                for k in range(len(Df[i][j]) - 1):
                    dd[sorted(DD)[k]] = k
                for k in range(len(Df[i][j]) - 1):
                    if Df[i][j][k] != ['0']:
                        d[i][j].append(dd[Df[i][j][k]])
                if Df[i][j] != ['0']:
                    d[i][j] = Permutation(d[i][j]).signature() * int(Df[i][j][-1])
                else:
                    d[i][j] = 0
                DDdum.append(DD)
            BDf[tuple(EsB[i])] = tuple(DDdum)
            
        #constructs coboundary matrices whose entries consist of permutation signatures
        DfM = np.zeros((len(EsB2), len(EsB)))
        for i in range(len(EsB2)):
                for j in range(len(EsB)):
                    for k in range(len(BDf[tuple(EsB[j])])):
                        if set(tuple(EsB2[i])) == set(BDf[tuple(EsB[j])][k]):
                            DfM[i][j] = d[j][k]
        
                            

        return DfM
        
    
    
    P,L,U = lu(DfMAT(V, E, 7))
    plt.figure(figsize=(8, 8))
    plt.spy(DfMAT(V, E, 7) == 1, color='red', marker='o', markersize = 2.0, label='Value 1')
    plt.spy(DfMAT(V, E, 7) == -1, color='blue', marker='o', markersize = 2.0, label='Value 1')
    plt.show()
    plt.spy(DfMAT(V, E, 8) == 1, color='red', marker='o', markersize = 1.0, label='Value 1')
    plt.spy(DfMAT(V, E, 8) == -1, color='blue', marker='o', markersize = 1.0, label='Value 1')
    plt.show()
    plt.spy(DfMAT(V, E, 9) == 1, color='red', marker='o', markersize = 1.0, label='Value 1')
    plt.spy(DfMAT(V, E, 9) == -1, color='blue', marker='o', markersize = 1.0, label='Value 1')
    plt.show()
    
    
    return G, D, P, L, U
