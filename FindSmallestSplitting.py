from RadicalIsog.dim2 import ThetaCGLDim2
from utilities import *
from FindSplitting import FindSmallSplitting
import itertools 

from sage.all import GF, Matrix, vector 
from utilities import _random_supersingular_curve
import time

# Fix an order of the eight bits
ind_order = [[0,0,0],[1,0,0],[0,1,0],[0,0,1],[1,1,0],[1,0,1],[0,1,1],[1,1,1]]

def FindSmallestSplitting(E, n):
    '''
        Repeatedly using `FindSmallEndomorphism` until `FindSmallEndomorphism` returns None which 
        means there are no shorter splittings.
    '''
    
    i = 1
    number_tested_blocks = n 
    while i > 0:
        null_list, _ = FindSmallSplitting(E, E, number_tested_blocks, 0)
        if number_tested_blocks == n and null_list == None:
            raise ValueError('Too small.')
        if null_list == None:
            return number_tested_blocks + 1
        
        # Recall null_list = [O0,O1,...] 
        # #O0 and O1 represent the same surface.
        # m null points represent a length-(m-1) path
        leng_null = len(null_list) - 2
        
        if number_tested_blocks == leng_null:
            number_tested_blocks -= 1
        else:
            number_tested_blocks = leng_null
            

def DirectlyCheck(start, start_testnumber, end_testnumber):
    assert start_testnumber <= end_testnumber
    foundsplit = False
    for size in range(start_testnumber, end_testnumber+1):
        for subset in itertools.product(ind_order, repeat=size):
            MSG = [item for sublist in subset for item in sublist]
            _, null_list, win_list = start.FindSplitting_without_padding(MSG)
            if win_list:
                foundsplit = True
                break 
        if foundsplit:
            break
    if win_list: 
        return null_list, len(win_list) 
    else:
        return None, None 

'''
#Usage of Brute-Force search
a = 5
b = 3
p = 2**a*3**b - 1
F = GF(p)
Fp2 = GF(p**2, name="i", modulus=[1,0,1])
i = Fp2.gen()
E = _random_supersingular_curve(Fp2)

start0 = ThetaCGLDim2.from_elliptic_curves(E, E)
i = Fp2.gen()
AUTO_M = Matrix(Fp2, 4, 4, [1, i, 1, i, 1, -i, -1, i, 1, i, -1, -i, -1, i, -1, i]).inverse()
start =  AUTO_M * vector(list(start0.domain))

start3 = time.time()
m3_null, m3_len = DirectlyCheck(ThetaCGLDim2(start), 3, 8)
end3 = time.time()
print(f"M3_leng {m3_len}")
print(f"M3_time {end3-start3}")

# Usage of FindSmallestSplitting
lengg = FindSmallestSplitting(E, 8)
print(lengg)
'''