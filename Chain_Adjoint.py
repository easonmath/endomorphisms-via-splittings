from utilities import *
from RadicalIsog.dim1 import ThetaCGL
from Theta import ThetaModel, index_list, Level4_even_square
from RadicalIsog.dim2 import ThetaCGLDim2
from Chain import *
from sage.all import ideal, vector, PolynomialRing
from sage.structure.element import get_coercion_model
cm = get_coercion_model()

class ADJOINT(ThetaModel):
    def __init__(self, null):
        super().__init__(null)
        
    def AdjointFind4Torsion(self, null_theta):
        '''
        Input the theta null point (a:b:c:d),
        we want to find the four torsion S_1' lying over S_1=(b:a:d:c)
        '''
        Fp2 = self._base
        R = PolynomialRing(Fp2, 'r', 1) 
        r0 = R.gens()[0]
        a0,a1,a2,a3 = null_theta
        #S1_theta = [a1, a0, a3, a2]
        
        level4 = Level4_even_square(null_theta)
        zero_ind = index_list[level4.index(0)]
        trans_mat, trans_coord = self.AutoToProdTheta(null_theta, zero_ind)
        assert Level4_even_square(trans_coord).index(0) == 9
        trans_mat_inv = trans_mat.inverse()
        # New null pt
        pa0, pa1, pa2, pa3 = trans_coord
        # Compute the dual theta yi of another ppas B
        x0, x1, x2, x3 = ThetaCGLDim2.hadamard(pa0 * pa0, pa1 * pa1, pa2 * pa2, pa3 * pa3)
        y0, y1, y2, y3 = x0, sqrt_Fp2(x0 * x1), sqrt_Fp2(x0 * x2), sqrt_Fp2(x0 * x3)
        # Doubling the 4-tor w.r.t. new null pt
        s0, s1, s2, s3 = trans_mat * vector([r0, r0, Fp2(1), Fp2(1)])
        # isog
        s0, s1, s2, s3 = ThetaCGLDim2.hadamard(s0*s0,s1*s1,s2*s2,s3*s3)
        s0, s1, s2, s3 = s0*y1*y2*y3, s1*y0*y2*y3, s2*y0*y1*y3, s3*y0*y1*y2
        # dual
        s0, s1, s2, s3 = ThetaCGLDim2.hadamard(s0*s0,s1*s1,s2*s2,s3*s3)
        s0, s1, s2, s3 = s0*pa1*pa2*pa3, s1*pa0*pa2*pa3, s2*pa0*pa1*pa3, s3*pa0*pa1*pa2
        # back to A
        s0, s1, s2, s3 = trans_mat_inv * vector([s0, s1, s2, s3])
        # desired: (a1,a0,a3,a2)
        I = ideal([s0*a2-a1*s3, s1*a2-a0*s3, s2*a2-a3*s3])
        sol = I.variety()
        #Recall that we are now on a transferred A, we need to go back.
        isogcls = ISOG(null_theta)
        correct_list = []
        for tor4 in sol:
            tor_4 = [tor4[r0], tor4[r0], Fp2(1), Fp2(1)]
            if not any(isogcls.equiv_pts(P,tor_4) for P in correct_list):
                correct_list.append(tor_4)
        return correct_list[0]
    
    def AdjointGluingEvaluation(self, E1E2_null_prod, null_list, P1_Weier, P2_Weier, trans_mat):
        '''
        (P1,P2) in E1*E2 (in product theta structure)
        T on E1E2_null => to theta model => to the product theta => to Weierstraß coord
        
        Add them in Weierstraß coordinates => turn to theta model =>
        trans_mat.inverse() to E1*E2 => compute the image of P in the irreducible surface
        '''
        
        E1E2_null = null_list[-1]
        previous_null = null_list[-2]
        E1_null, E2_null = ThetaModel.split(E1E2_null_prod)
        E1 = self.thetatomontgomery(E1_null)
        E2 = self.thetatomontgomery(E2_null)
        S = self.AdjointFind4Torsion(E1E2_null)
        S_prod = trans_mat * vector(S)
        
        ta1, ta2 = ThetaModel.split(S_prod)
        tb1, tb2 = ThetaModel.theta_point_to_montgomery_point(E1_null, ta1)
        tc1, tc2 = ThetaModel.theta_point_to_montgomery_point(E2_null, ta2)
        S11 = ThetaModel.to_points(E1, tb1, tb2)
        S12 = ThetaModel.to_points(E2, tc1, tc2)
        
        PS1_Weier = P1_Weier + S11
        PS2_Weier = P2_Weier + S12
        
        PS_theta_original = ThetaModel.montgomery_points_to_theta_point(E1_null, E2_null, PS1_Weier, PS2_Weier)
        PS_theta = trans_mat.inverse() * vector(PS_theta_original)

        P_theta_original = ThetaModel.montgomery_points_to_theta_point(E1_null, E2_null, P1_Weier, P2_Weier)
        P_theta = trans_mat.inverse() * vector(P_theta_original)
        
        # glue
        a0, a1, a2, a3 = previous_null
        ze_ind = next((i for i, x in enumerate([a0, a1, a2, a3]) if x == 0), None)
        # find the other three coordinates
        b0, b1, b2, b3 = P_theta
        d0, d1, d2, d3 = ThetaCGLDim2.hadamard(b0, b1, b2, b3)
        hsd0, hsd1, hsd2, hsd3 = ThetaCGLDim2.hadamard(d0*d0, d1*d1, d2*d2, d3*d3)
        a_list = [a0, a1, a2, a3]
        hsd_list = [hsd0, hsd1, hsd2, hsd3]
        assert a_list[ze_ind]==0
        assert hsd_list[ze_ind]==0
        a_list[ze_ind], a_list[0] = a_list[0], a_list[ze_ind]
        hsd_list[ze_ind], hsd_list[0] = hsd_list[0], hsd_list[ze_ind]
        #Y, Z, T = hsd_list[1]/a_list[1], hsd_list[2]/a_list[2], hsd_list[3]/a_list[3]
        Y, Z, T = hsd_list[1]*a_list[2]*a_list[3], hsd_list[2]*a_list[1]*a_list[3], hsd_list[3]*a_list[1]*a_list[2]
        
        PS0, PS1, PS2, PS3 = PS_theta
        dPS0, dPS1, dPS2, dPS3 = ThetaCGLDim2.hadamard(PS0, PS1, PS2, PS3)
        w0, w1, w2, w3 = ThetaCGLDim2.hadamard(dPS0 * dPS0, dPS1 * dPS1, dPS2 * dPS2, dPS3 * dPS3) 
        w_list = [w0, w1, w2, w3]
        assert w_list[ze_ind]==0
        w_list[ze_ind], w_list[0] = w_list[0], w_list[ze_ind]
        if ze_ind ==0: 
            # ze_ind =0 => (Y,Z,T)=(c1, c2, c3) and PTi=(0, y1X, y2T, y3Z)
            if Z != 0:
                PT3_inv = w_list[3]*a_list[1]*a_list[2]
                lam_inv = Z/PT3_inv 
            else:
                PT2_inv = w_list[2]*a_list[1]*a_list[3]
                lam_inv = T/PT2_inv
            X = w_list[1]*a_list[2]*a_list[3]
            X = X * lam_inv
        if ze_ind ==1:
            # ze_ind =1 => (Y,Z,T)=(c0, c2, c3) and PTi=(0, y0X, y2T, y3Z)
            if Z != 0:
                PT3_dinv = w_list[3]*a_list[1]*a_list[2]
                lam_inv = Z/PT3_dinv 
            else:
                PT2_inv = w_list[2]*a_list[1]*a_list[3] 
                lam_inv = T/PT2_inv
            X = w_list[1]*a_list[2]*a_list[3]
            X = X * lam_inv
        if ze_ind == 2:
            # ze_ind =2 => (Y,Z,T)=(c1, c0, c3) and pti=(0, y1Z, y0Y, y3X)
            if Z != 0:
                PT1_inv = w_list[1]*a_list[2]*a_list[3]
                lam_inv = Z/PT1_inv 
            else:
                PT2_inv = w_list[2]*a_list[1]*a_list[3]
                lam_inv = Y/PT2_inv
            X = w_list[3]*a_list[1]*a_list[2]
            X = X * lam_inv
        if ze_ind ==3:
            # ze_ind =3 => (Y,Z,T)=(c1, c2, c0) and pti=(0, y1T, y2X, y0Y)
            if T != 0:
                PT1_inv = w_list[1]*a_list[2]*a_list[3]
                lam_inv = T/PT1_inv
            else:
                PT3_inv = w_list[3]*a_list[1]*a_list[2]
                lam_inv = Y/PT3_inv
            X = w_list[2]*a_list[1]*a_list[3]
            X = X * lam_inv
        sol_list = [X, Y, Z, T]
        # Back to the correct order.
        sol_list[ze_ind], sol_list[0] = sol_list[0], sol_list[ze_ind]
        dc0, dc1, dc2, dc3 = sol_list
        
        return [dc0, dc1, dc2, dc3]
    
    def AdjointEvaluation(previous_null, P_theta):
        a0, a1, a2, a3 = previous_null
        b0, b1, b2, b3 = P_theta
        d0, d1, d2, d3 = ThetaCGLDim2.hadamard(b0, b1, b2, b3)
        dx0, dx1, dx2, dx3 = ThetaCGLDim2.hadamard(d0*d0, d1*d1, d2*d2, d3*d3)
        #dc0, dc1, dc2, dc3 = dx0/a0, dx1/a1, dx2/a2, dx3/a3
        dc0, dc1, dc2, dc3 = dx0*a1*a2*a3, dx1*a0*a2*a3, dx2*a0*a1*a3, dx3*a0*a1*a2
        return [dc0, dc1, dc2, dc3]
    
    def AdjointChainEvaluation(self, null_list, P1_Weier, P2_Weier, AUTO_M, iso_mat):
        E1E2_null_prod = iso_mat * vector(null_list[-1])
        # Gluing
        P_theta = self.AdjointGluingEvaluation(E1E2_null_prod, null_list, P1_Weier, P2_Weier, iso_mat)
        # Compute the chain
        coord = P_theta
        reverse_null_list = null_list[::-1]
        for i in range(len(null_list)-3):
            previous_null = reverse_null_list[i+2]
            coord = ADJOINT.AdjointEvaluation(previous_null, coord)
        # Back to E*E in product structure
        coord = AUTO_M.inverse() * vector(coord)
        
        return coord