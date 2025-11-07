#from RadicalIsog.dim2 import ThetaCGLDim2
import utilities
from utilities import *
from sage.all import EllipticCurve, Matrix, vector
from sage.structure.element import get_coercion_model
cm = get_coercion_model()

'''
Almost all the functions below comes from
https://github.com/ThetaIsogenies/two-isogenies
'''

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

def Level4_even_square(coord):
    assert len(coord) == 4
    a0, a1, a2, a3 = coord
    a00 = a0 * a0
    a11 = a1 * a1
    a22 = a2 * a2 
    a33 = a3 * a3
    a01 = a0 * a1
    a23 = a2 * a3
    a02 = a0 * a2 
    a13 = a1 * a3
    a03 = a0 * a3 
    a12 = a1 * a2
    
    level4_null_pt_sq_even = [0,0,0,0,0,0,0,0,0,0]
    
    #00\\00
    level4_null_pt_sq_even[0] = a00 + a11 + a22 + a33
    
    #10\\00
    level4_null_pt_sq_even[1] = a00 - a11 + a22 - a33
    
    #01\\00
    level4_null_pt_sq_even[2] = a00 + a11 - a22 - a33

    #11\\00
    level4_null_pt_sq_even[3] = a00 - a11 - a22 + a33
    
    #00\\10
    level4_null_pt_sq_even[4] = 2*a01 + 2*a23 
    #01\\10
    level4_null_pt_sq_even[5] = 2*a01 - 2*a23 

    #00\\01
    level4_null_pt_sq_even[6] = 2*a02 + 2*a13 
    #10\\01
    level4_null_pt_sq_even[7] = 2*a02 - 2*a13 

    #00\\11
    level4_null_pt_sq_even[8] = 2*a03 + 2*a12 
    #11\\11
    level4_null_pt_sq_even[9] = 2*a03 - 2*a12 

    return level4_null_pt_sq_even

class ThetaModel:
    def __init__(self, null):
        self._base = cm.common_parent(*(c.parent() for c in null))
        self.i = self._base.gen()

    def AutoToProdTheta(self, level_2_coord, zero_position):
        '''
        given a coordinates of a reducible ppas, outputs the correct automorphism for 
        going the product theta structure.
        '''
        Fp2 = self._base
        i = Fp2.gen()
        splitting_map = {
            (0,0,0,0): [1, i, 1, i, 1, -i, -1, i, 1, i, -1, -i, -1, i, -1, i],
            (1,0,0,0): [1, 1, 1, 1, 1, -1, -1, 1, 1, 1, -1, -1, -1, 1, -1, 1],
            (0,1,0,0): [1, 1, 1, 1, 1, -1, 1, -1, 1, -1, -1, 1, -1, -1, 1, 1],
            (1,1,0,0): [1, 1, 1, 1, 1, -1, 1, -1, 1, 1, -1, -1, -1, 1, 1, -1],
            (0,0,1,0): [1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, -1, 0, 0],
            (0,1,1,0): [1, 1, 1, 1, 1, -1, 1, -1, 1, -1, -1, 1, 1, 1, -1, -1],
            (0,0,0,1): [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0],
            (1,0,0,1): [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0],
            (0,0,1,1): [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, -1],
            (1,1,1,1): [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1],
            }
        trans_matrix = Matrix(Fp2, 4, 4, splitting_map[zero_position])
        coord_vec = vector(level_2_coord)
        trans_level_2_coord = trans_matrix * coord_vec
        return trans_matrix, trans_level_2_coord

    def thetatomontgomery(self, dimonetheta):
        a,b = dimonetheta
        aa = a**2
        bb = b**2
        T1 = aa+bb
        T2 = aa-bb
        A = -(T1**2 + T2**2) / (T1 * T2)

        E = EllipticCurve(self._base, [0, A, 0, 1, 0])
        return E
    
    # No self. 
    
    def ProdThetaPoints(P1_theta_coord, P2_theta_coord):
        a1, b1 = P1_theta_coord
        a2, b2 = P2_theta_coord

        return (a1 * a2, a1 * b2, b1 * a2, b1 * b2)
    
    def montgomery_curve_to_theta_null_point(E):
        # Extract A from curve equation
        A = montgomery_coefficient(E)

        # alpha is a root of
        # x^2 + Ax + 1
        disc = A * A - 4
        assert disc.is_square()

        d = sqrt_Fp2(disc)
        alpha = (-A + d) / 2

        # The theta coordinates a^2 and b^2
        # are related to alpha
        aa = alpha + 1
        bb = alpha - 1

        aabb = aa * bb
        ab = sqrt_Fp2(aabb)
        return [ab, bb]

    def montgomery_point_to_theta_point(O0, P):
        if P.is_zero():
            return O0[:]

        a, b = O0
        X, Z = P[0], P[2]
        if X == Z and Z == 0:  # Do not forget the origin
            return (a, b)
        else:
            U = a * (X - Z)
            V = b * (X + Z)
            return (U, V)
        
    # Transfer a point in elliptic product to theta coordinate.
    def montgomery_points_to_theta_point(null_theta_E1, null_theta_E2, P1, P2):
        O1 = ThetaModel.montgomery_point_to_theta_point(null_theta_E1, P1)
        O2 = ThetaModel.montgomery_point_to_theta_point(null_theta_E2, P2)

        return ThetaModel.ProdThetaPoints(O1,O2)

    def theta_point_to_montgomery_point(O0, O):
        a, b = O0
        U, V = O
        X = a * V + b * U
        Z = a * V - b * U

        return (X, Z)

    def to_points(E, X, Z):
        """
        Given the (X : Z) point on the KummerLine of E compute the point
            ±P = (X : Y : Z) on the curve
        """
        if Z == 0:
            return E(0)

        x = X / Z

        A = E.a_invariants()[1]
        y2 = x * (x**2 + A * x + 1)
        y = sqrt_Fp2(y2)

        return E(x, y)

    def split(P):
        a,b,c,d = P
        if a != 0 or b!=0:
            P2 = (a,b)
        else:
            P2 = (c,d)
        if a !=0 or c!=0:
            P1 = (a,c)
        else:
            P1 = (b,d)
        return P1,P2