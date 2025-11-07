from utilities import *
from Theta import  Level4_even_square
from RadicalIsog.dim2 import ThetaCGLDim2
from sage.all import vector, Matrix, randint, GF
from utilities import _random_supersingular_curve
import time

index_list = [(0, 0, 0, 0),
    (1, 0, 0, 0),
    (0, 1, 0, 0),
    (1, 1, 0, 0),
    (0, 0, 1, 0),
    (0, 1, 1, 0),
    (0, 0, 0, 1),
    (1, 0, 0, 1),
    (0, 0, 1, 1),
    (1, 1, 1, 1)]


def CanonicalNullPoint(E_start):
    """
    Compute a theta null point O1 of E_start x E_start (as in ...),
    so that the canonical (2,2)-isogeny is a gluing.
    """

    Fp2 = E_start.base_field()
    i = Fp2.gen()
    O0 = ThetaCGLDim2.from_elliptic_curves(E_start, E_start)
    AUTO_M = Matrix(Fp2, 4, 4, [1, i, 1, i, 1, -i, -1, i, 1, i, -1, -i, -1, i, -1, i]).inverse()
    O1 = AUTO_M * vector(list(O0.domain))
    return tuple(O1)

def radical_2isogeny_1(O1):
    """
    We compute the "first part" of the radical 2-isogeny.
    The output is (y0,y1,y2,y3).
    """
    a0, a1, a2, a3 = O1
    x0, x1, x2, x3 = ThetaCGLDim2.hadamard(a0 * a0, a1 * a1, a2 * a2, a3 * a3)

    # Ensure that the zero coordinate is not x0
    zero_index = 3
    xi_list = [x0, x1, x2, x3]
    for i, xi in enumerate(xi_list):
        if xi.is_zero():
            #print("We will have a redundant bit...")
            zero_index = i
            break
    xi_list[zero_index], xi_list[3] = xi_list[3], xi_list[zero_index]
    x0, x1, x2, x3 = xi_list

    y0 = x0
    y1 = sqrt_Fp2(x0 * x1)
    y2 = sqrt_Fp2(x0 * x2)
    y3 = sqrt_Fp2(x0 * x3)

    return (y0,y1,y2,y3), zero_index

def radical_2isogeny_2(yy, zero_index=3, bits=[0,0,0]):
    """
        We compute the second part of the 2-isogeny,
        where the output depends on the bits.
    """
    y0,y1,y2,y3 = yy

    if bits[0] == 1:
        y1 = -y1
    if bits[1] == 1:
        y2 = -y2
    if bits[2] == 1:
        y3 = -y3

    # If we swapped coordinates, swap them back
    yi_list = [y0, y1, y2, y3]
    yi_list[zero_index], yi_list[3] = yi_list[3], yi_list[zero_index]
    y0, y1, y2, y3 = yi_list

    b0, b1, b2, b3 = ThetaCGLDim2.hadamard(y0, y1, y2, y3)

    return (b0, b1, b2, b3)


def radical_2isogeny_simple(O1, bits=[0, 0, 0]):
        """
        Given a level 2-theta null point, compute a 2-isogeneous theta null
        point
        """
        a0, a1, a2, a3 = O1
        x0, x1, x2, x3 = ThetaCGLDim2.hadamard(a0 * a0, a1 * a1, a2 * a2, a3 * a3)

        # Ensure that the zero coordinate is not x0
        zero_index = 3
        xi_list = [x0, x1, x2, x3]
        for i, xi in enumerate(xi_list):
            if xi.is_zero():
                #print("We will have a redundant bit...")
                zero_index = i
                break
        xi_list[zero_index], xi_list[3] = xi_list[3], xi_list[zero_index]
        x0, x1, x2, x3 = xi_list

        y0 = x0
        y1 = sqrt_Fp2(x0 * x1)
        y2 = sqrt_Fp2(x0 * x2)
        y3 = sqrt_Fp2(x0 * x3)

        if bits[0] == 1:
            y1 = -y1
        if bits[1] == 1:
            y2 = -y2
        if bits[2] == 1:
            y3 = -y3

        # If we swapped coordinates, swap them back
        yi_list = [y0, y1, y2, y3]
        yi_list[zero_index], yi_list[3] = yi_list[3], yi_list[zero_index]
        y0, y1, y2, y3 = yi_list

        b0, b1, b2, b3 = ThetaCGLDim2.hadamard(y0, y1, y2, y3)

        return (b0, b1, b2, b3)

def is_split(O1):
    """
    Returns True if one of the level-4 theta null points vanishes.
    """
    L = list(O1)
    level4_even_coord = Level4_even_square(L)
    counter = level4_even_coord.count(0)
    assert counter <= 1
    return counter == 1


def FindSplitting_random(E1, E2, N=1000):
    """
        Take random msg of length p as input, and try another msg 
        if not splits.
    """
    Fp2 = E1.base_field()
    p = Fp2.characteristic()
    i = Fp2.gen()
    O0 = ThetaCGLDim2.from_elliptic_curves(E1, E2)
    AUTO_M = Matrix(Fp2, 4, 4, [1, i, 1, i, 1, -i, -1, i, 1, i, -1, -i, -1, i, -1, i]).inverse()
    O1 = AUTO_M * vector(list(O0.domain))
    visited_number = 0
    for _ in range(N):
        null_list = [list(O0.domain), O1]
        mult = p // 256
        MESSAGE = sum([GenhashMESSAGE(200) for _ in range(mult)], [])
        r = len(MESSAGE) % 3 
        if r != 0:
            MESSAGE += [0]*(3-r)
        for x in range(0, len(MESSAGE), 3):
            bits = MESSAGE[x:x+3]
            next_O = radical_2isogeny_simple(null_list[-1], bits)
            null_list.append(next_O)
            visited_number += 1
            if is_split(next_O):
                return null_list, visited_number
    else:
        return None, None
    
def FindSplitting(E1, E2):
    """
        Keep going by randomly generating a chunk for each round.
    """
    Fp2 = E1.base_field()
    p = Fp2.characteristic()
    i = Fp2.gen()
    O0 = ThetaCGLDim2.from_elliptic_curves(E1, E2)
    AUTO_M = Matrix(Fp2, 4, 4, [1, i, 1, i, 1, -i, -1, i, 1, i, -1, -i, -1, i, -1, i]).inverse()
    O1 = AUTO_M * vector(list(O0.domain))
    find = False
    null_list = [list(O0.domain), O1]
    while not find:
        random_choice = [randint(0, 1) for _ in range(3)]
        next_O = radical_2isogeny_simple(null_list[-1],random_choice)
        null_list.append(next_O)
        if is_split(next_O):
            return null_list

def FindSmallSplitting(E1, E2, N=10, randomize=0, count_steps=False):
    """
    On input E_start, find a (2^n,2^n) product isogeny
    E_start^2 -> E1 x E2,
    with n<N.
    When randomize is > 0, we first walk a few steps away from the starting
    curve. This produces a larger endomorphism but usually finds faster results.
    """
    Fp2 = E1.base_field()
    p = Fp2.characteristic()
    i = Fp2.gen()
    O0 = ThetaCGLDim2.from_elliptic_curves(E1, E2)
    AUTO_M = Matrix(Fp2, 4, 4, [1, i, 1, i, 1, -i, -1, i, 1, i, -1, -i, -1, i, -1, i]).inverse()
    
    O1 = AUTO_M * vector(list(O0.domain))
    null_list = [O1]
    sqrt_list = [] # we save the square-roots for simplicity.
    #This is not strictly necessary, one can also compute them from the null point.
    Signs = [[k%2,(k//2)%2, (k//4)%2] for k in range(8)]
    i = 0
    jj = [0]
    extra_j = [0] * randomize
    count = 0
    if randomize > 0:
        for _ in range(randomize):
            yy,zero_index = radical_2isogeny_1(null_list[-1])
            next_O = radical_2isogeny_2(yy,zero_index=zero_index)
            null_list.append(next_O)
    while i >= 0:
        if i == N-1:
            #test one more isogeny
            yy, zero_index = radical_2isogeny_1(null_list[-1])
            next_O = radical_2isogeny_2(yy, zero_index=zero_index, bits=Signs[jj[i]])
            count += 1
            if is_split(next_O):
                null_list.append(next_O)
                jj = jj[:len(null_list)-1]
                null_list.insert(0,list(O0.domain))
                if count_steps:
                    return null_list, extra_j + jj, count
                return null_list, extra_j + jj
            jj[i] = 0
            jj[i-1] = jj[i-1] + 1
            i = i - 1
            null_list.pop()
        elif jj[i] == 8:
            jj[i] = 0
            jj[i-1] = jj[i-1] + 1
            i = i - 1
            null_list.pop()
            sqrt_list.pop()
        else:
            if jj[i] == 0:
                yy,zero_index = radical_2isogeny_1(null_list[-1])
                sqrt_list.append((yy,zero_index))
            else:
                yy,zero_index = sqrt_list[-1]
            next_O = radical_2isogeny_2(yy, zero_index=zero_index, bits=Signs[jj[i]])
            count += 1
            null_list.append(next_O)
            if is_split(next_O):
                jj = jj[:len(null_list)-1]
                null_list.insert(0,list(O0.domain))
                if count_steps:
                    return null_list, extra_j + jj, count
                return null_list, extra_j + jj
            if len(jj) < i+2:
                jj.append(0)
            jj[i+1] = 0
            i = i + 1
    if count_steps:
        return None, None, count
    return None, None
