from collections import namedtuple
from RadicalIsog.cgl import CGL
from RadicalIsog.dim1 import ThetaCGL
from Theta import Level4_even_square

ThetaNullPointDim2 = namedtuple("ThetaNullPoint_dim_2", "a0 a1 a2 a3")



class ThetaCGLDim2(CGL):
    def __init__(self, domain, chunk=3, **kwds):
        super().__init__(domain, chunk=chunk, **kwds)
    
    @classmethod
    def from_null_coords(cls, coords):
        assert len(coords) == 4
        OO = ThetaNullPointDim2(*coords)
        return cls(OO)

    @classmethod
    def from_elliptic_curves(cls, E1, E2):
        O1 = ThetaCGL(E1)
        O2 = ThetaCGL(E2)
        a0, a1 = O1.domain
        b0, b1 = O2.domain
        OO = ThetaNullPointDim2(a0 * b0, a0 * b1, a1 * b0, a1 * b1)
        return cls(OO)

    @staticmethod
    def hadamard(x, y, z, t):
        return (x + y + z + t, x - y + z - t, x + y - z - t, x - y - z + t)

    def radical_2isogeny(self, bits=[0, 0, 0]):
        """
        Given a level 2-theta null point, compute a 2-isogeneous theta null
        point
        """
        a0, a1, a2, a3 = self.domain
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
        y1 = self.sqrt(x0 * x1)
        y2 = self.sqrt(x0 * x2)
        y3 = self.sqrt(x0 * x3)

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
        
        return ThetaNullPointDim2(b0, b1, b2, b3)

    def advance(self, bits=[0, 0, 0]):
        O1 = self.radical_2isogeny(bits)
        return ThetaCGLDim2(O1)

    def advance_prime(self, bits=[0, 0, 0]):
        A = ThetaCGLDim2(self.radical_2isogeny(bits))
        L = list(A.domain)
        b0,b1,b2,b3 = L
        level4_even_coord = Level4_even_square(L)
        counter = level4_even_coord.count(0)
        assert counter <= 1
        if counter == 1:
            return ThetaCGLDim2(ThetaNullPointDim2(b0, b1, b2, b3)), L, True 
        else:
            return ThetaCGLDim2(ThetaNullPointDim2(b0, b1, b2, b3)), L, False
    

    def to_hash(self):
        a0, a1, a2, a3 = self.domain
        a0_inv = 1 / a0
        return (a1 * a0_inv, a2 * a0_inv, a3 * a0_inv)
    

