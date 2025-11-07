from utilities import *
from RadicalIsog.dim1 import ThetaCGL
from Theta import ThetaModel, index_list, Level4_even_square
from RadicalIsog.dim2 import ThetaCGLDim2
from sage.all import ideal, vector, PolynomialRing
from sage.structure.element import get_coercion_model
cm = get_coercion_model()

class ISOG(ThetaModel):
    def __init__(self, null):
        super().__init__(null)
        
    def equiv_pts(self, List1, List2):
        '''
        Check whether the given two lists are equivalent. 
        '''
        Fp2 = self._base
        List1 = list(map(Fp2, List1))
        List2 = list(map(Fp2, List2))
        Rat = []
        for i, a in enumerate(List2):
            if a == 0 and List1[i] != 0:
                return False
            if a == 0 and List1[i] == 0:
                pass
            else:
                Rat.append(List1[i]/a)
        return all(ratio == Rat[0] for ratio in Rat)
    
    def Find4Torsion(self, null_theta):
        '''
        Given the null point (a:b:c:d),
        we want to find the 4-torsion point T_1' lying over (a:-b:c:-d)
        '''
        Fp2 = self._base
        R = PolynomialRing(Fp2, 'r', 1) 
        r0 = R.gens()[0]

        a0,a1,a2,a3 = null_theta
        # Q1_theta = [a0, -a1, a2, -a3]
        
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
        s0, s1, s2, s3 = trans_mat * vector([r0, 0, 1, 0])
        # isog
        s0, s1, s2, s3 = ThetaCGLDim2.hadamard(s0*s0, s1*s1, s2*s2, s3*s3)
        s0, s1, s2, s3 = s0*y1*y2*y3, s1*y0*y2*y3, s2*y0*y1*y3, s3*y0*y1*y2
        # dual
        s0, s1, s2, s3 = ThetaCGLDim2.hadamard(s0*s0,s1*s1,s2*s2,s3*s3)
        s0, s1, s2, s3 = s0*pa1*pa2*pa3, s1*pa0*pa2*pa3, s2*pa0*pa1*pa3, s3*pa0*pa1*pa2
        # back to A
        s0,s1,s2,s3 = trans_mat_inv * vector([s0,s1,s2,s3])
        # desired: [a0, -a1, a2, -a3]
        I = ideal([s0*a3+a0*s3, s1*a3-a1*s3, s2*a3+a2*s3])
        sol = I.variety()
        correct_list = []
        for tor4 in sol:
            tor_4 = [tor4[r0],0,Fp2(1),0]
            if not any(self.equiv_pts(P,tor_4) for P in correct_list):
                correct_list.append(tor_4)
        return correct_list[0]
    
    def GluingEvaluation(self, original_null, null, next_null, P1_Weier, P2_Weier, AUTO_M):
        '''
        P_start on the original_null
        T on the null => to theta model => to the original_null => to Weierstraß coord
        
        Add them in Weierstraß coordinates => turn to theta model => 
        auto to the surface with null => compute the image of P in the next_null
        '''
        E_start_null_point,_ = ThetaModel.split(original_null)
        E_start = self.thetatomontgomery(E_start_null_point)
        T = self.Find4Torsion(null)
        T_origin = AUTO_M.inverse() * vector(T)

        ta1, ta2 = ThetaModel.split(T_origin)
        tb1, tb2 = ThetaModel.theta_point_to_montgomery_point(E_start_null_point, ta1)
        tc1, tc2 = ThetaModel.theta_point_to_montgomery_point(E_start_null_point, ta2)
        T11 = ThetaModel.to_points(E_start, tb1, tb2)
        T12 = ThetaModel.to_points(E_start, tc1, tc2)

        PT1_Weier = P1_Weier + T11 
        PT2_Weier = P2_Weier + T12 
        
        PT_theta_original = ThetaModel.montgomery_points_to_theta_point(E_start_null_point, E_start_null_point, PT1_Weier, PT2_Weier)
        PT_theta = AUTO_M * vector(PT_theta_original)

        P_theta_original = ThetaModel.montgomery_points_to_theta_point(E_start_null_point, E_start_null_point, P1_Weier, P2_Weier)
        P_theta = AUTO_M * vector(P_theta_original)

        # Dual of the next_dull
        n0, n1, n2, n3 = next_null
        y0, y1, y2, y3 = ThetaCGLDim2.hadamard(n0, n1, n2, n3)
        ze_ind = next((i for i, x in enumerate([y0, y1, y2, y3]) if x == 0), None)
        
        # Compute the image
        b0, b1, b2, b3 = P_theta
        z0, z1, z2, z3 = ThetaCGLDim2.hadamard(b0 * b0, b1 * b1, b2 * b2, b3 * b3)
        y_list = [y0, y1, y2, y3] 
        assert y_list[ze_ind]==0
        z_list = [z0, z1, z2, z3] 
        assert z_list[ze_ind]==0
        z_list[ze_ind], z_list[0] = z_list[0], z_list[ze_ind]
        y_list[ze_ind], y_list[0] = y_list[0], y_list[ze_ind]
        
        #Y, Z, T = z_list[1]/y_list[1], z_list[2]/y_list[2], z_list[3]/y_list[3]
        Y, Z, T = z_list[1]*y_list[2]*y_list[3], z_list[2]*y_list[1]*y_list[3], z_list[3]*y_list[1]*y_list[2]
        PT0, PT1, PT2, PT3 = PT_theta
        PT0, PT1, PT2, PT3 = ThetaCGLDim2.hadamard(PT0 * PT0, PT1 * PT1, PT2 * PT2, PT3 * PT3)
        PT_list = [PT0, PT1, PT2, PT3]
        assert PT_list[ze_ind]==0
        PT_list[ze_ind], PT_list[0] = PT_list[0], PT_list[ze_ind]
        
        if ze_ind ==0: 
            # ze_ind =0 => (Y,Z,T)=(c1, c2, c3) and PTi=(0, y1X, y2T, y3Z)
            if Z != 0:
                PT3_inv = PT_list[3]*y_list[1]*y_list[2]
                lam_inv = Z/PT3_inv 
            else:
                PT2_inv = PT_list[2]*y_list[1]*y_list[3]
                lam_inv = T/PT2_inv
            X = PT_list[1]*y_list[2]*y_list[3]
            X = X * lam_inv
        if ze_ind ==1:
            # ze_ind =1 => (Y,Z,T)=(c0, c2, c3) and PTi=(0, y0X, y2T, y3Z)
            if Z != 0:
                PT3_dinv = PT_list[3]*y_list[1]*y_list[2]
                lam_inv = Z/PT3_dinv 
            else:
                PT2_inv = PT_list[2]*y_list[1]*y_list[3]
                lam_inv = T/PT2_inv
            X = PT_list[1]*y_list[2]*y_list[3]
            X = X * lam_inv
        if ze_ind == 2:
            # ze_ind =2 => (Y,Z,T)=(c1, c0, c3) and pti=(0, y1Z, y0Y, y3X)
            if Z != 0:
                PT1_inv = PT_list[1]*y_list[2]*y_list[3]
                lam_inv = Z/PT1_inv 
            else:
                PT2_inv = PT_list[2]*y_list[1]*y_list[3]
                lam_inv = Y/PT2_inv
            X = PT_list[3]*y_list[1]*y_list[2]
            X = X * lam_inv
        if ze_ind ==3:
            # ze_ind =3 => (Y,Z,T)=(c1, c2, c0) and pti=(0, y1T, y2X, y0Y)
            if T != 0:
                PT1_inv = PT_list[1]*y_list[2]*y_list[3]
                lam_inv = T/PT1_inv
            else:
                PT3_inv = PT_list[3]*y_list[1]*y_list[2]
                lam_inv = Y/PT3_inv
            X = PT_list[2]*y_list[1]*y_list[3]
            X = X * lam_inv
        preperm_list = [X, Y, Z, T]
        
        preperm_list[ze_ind], preperm_list[0] = preperm_list[0], preperm_list[ze_ind]
        X, Y, Z, T = preperm_list
        c0, c1, c2, c3 = ThetaCGLDim2.hadamard(X, Y, Z, T)

        return [c0, c1, c2, c3]
    
    def Evaluation(next_theta, theta_coord):
        '''
        For a given point P on A, we want to compute its image under A ---> B
        where dual null pt of B has no zero.
        '''
        n0, n1, n2, n3 = next_theta
        y0, y1, y2, y3 = ThetaCGLDim2.hadamard(n0, n1, n2, n3)
        b0, b1, b2, b3 = theta_coord
        z0, z1, z2, z3 = ThetaCGLDim2.hadamard(b0 * b0, b1 * b1, b2 * b2, b3 * b3)
        #d0, d1, d2, d3 = z0/y0, z1/y1, z2/y2, z3/y3
        d0, d1, d2, d3 = z0*y1*y2*y3, z1*y0*y2*y3, z2*y0*y1*y3, z3*y0*y1*y2
        c0, c1, c2, c3 = ThetaCGLDim2.hadamard(d0, d1, d2, d3)
        return [c0,c1,c2,c3]

    # To make `Radical_DegreeCheck` clear, `Radical_Path` also send the image of 
    # E_1*E_2 into (E_1*E_2)_{prod}.
    # Take iso_mat as the identity matrix, then one has the image on E1*E2.
    def ChainEvaluation(self, null_list, P1_Weier, P2_Weier, AUTO_M, iso_mat):
        '''
        The inputed null_list must be:
        [null of E*E, transferred null of E*E, null of first irred, ..., null of last irred, null of E1*E2]
        
        The output of this Path is in (E1*E2)_{theta prod}. 
        If one somehow just want the output in E1*E2, one can set iso_mat = id
        '''
        P_theta = self.GluingEvaluation(null_list[0], null_list[1], null_list[2], P1_Weier, P2_Weier, AUTO_M)

        coord = P_theta
        for i in range(len(null_list)-3):
            coord = ISOG.Evaluation(null_list[i+3], coord)

        trans_coord = iso_mat * vector(coord)
        return trans_coord
    
######################### Algorithms for finding isogeny path #########################
    def GluingEvaluation_FindIsog(self, original_null, null, next_null, P1_Weier, P2_Weier, AUTO_M):
        E1_null_point,E2_null_point = ThetaModel.split(original_null)
        #E_start = self.thetatomontgomery(E_start_null_point)
        E1 = self.thetatomontgomery(E1_null_point)
        E2 = self.thetatomontgomery(E2_null_point)
        T = self.Find4Torsion(null)
        T_origin = AUTO_M.inverse() * vector(T)

        ta1, ta2 = ThetaModel.split(T_origin)
        tb1, tb2 = ThetaModel.theta_point_to_montgomery_point(E1_null_point, ta1)
        tc1, tc2 = ThetaModel.theta_point_to_montgomery_point(E2_null_point, ta2)
        T11 = ThetaModel.to_points(E1, tb1, tb2)
        T12 = ThetaModel.to_points(E2, tc1, tc2)

        PT1_Weier = P1_Weier + T11 
        PT2_Weier = P2_Weier + T12 
        
        PT_theta_original = ThetaModel.montgomery_points_to_theta_point(E1_null_point, E2_null_point, PT1_Weier, PT2_Weier)
        PT_theta = AUTO_M * vector(PT_theta_original)

        P_theta_original = ThetaModel.montgomery_points_to_theta_point(E1_null_point, E2_null_point, P1_Weier, P2_Weier)
        P_theta = AUTO_M * vector(P_theta_original)

        # Dual of the next_dull
        n0, n1, n2, n3 = next_null
        y0, y1, y2, y3 = ThetaCGLDim2.hadamard(n0, n1, n2, n3)
        ze_ind = next((i for i, x in enumerate([y0, y1, y2, y3]) if x == 0), None)
        
        # Compute the image
        b0, b1, b2, b3 = P_theta
        z0, z1, z2, z3 = ThetaCGLDim2.hadamard(b0 * b0, b1 * b1, b2 * b2, b3 * b3)
        y_list = [y0, y1, y2, y3] 
        assert y_list[ze_ind]==0
        z_list = [z0, z1, z2, z3] 
        assert z_list[ze_ind]==0
        z_list[ze_ind], z_list[0] = z_list[0], z_list[ze_ind]
        y_list[ze_ind], y_list[0] = y_list[0], y_list[ze_ind]
        
        Y, Z, T = z_list[1]*y_list[2]*y_list[3], z_list[2]*y_list[1]*y_list[3], z_list[3]*y_list[1]*y_list[2]
        PT0, PT1, PT2, PT3 = PT_theta
        PT0, PT1, PT2, PT3 = ThetaCGLDim2.hadamard(PT0 * PT0, PT1 * PT1, PT2 * PT2, PT3 * PT3)
        PT_list = [PT0, PT1, PT2, PT3]
        assert PT_list[ze_ind]==0
        PT_list[ze_ind], PT_list[0] = PT_list[0], PT_list[ze_ind]
        
        if ze_ind ==0: 
            if Z != 0:
                PT3_inv = PT_list[3]*y_list[1]*y_list[2]
                lam_inv = Z/PT3_inv 
            else:
                PT2_inv = PT_list[2]*y_list[1]*y_list[3]
                lam_inv = T/PT2_inv
            X = PT_list[1]*y_list[2]*y_list[3]
            X = X * lam_inv
        if ze_ind ==1:
            if Z != 0:
                PT3_dinv = PT_list[3]*y_list[1]*y_list[2]
                lam_inv = Z/PT3_dinv 
            else:
                PT2_inv = PT_list[2]*y_list[1]*y_list[3]
                lam_inv = T/PT2_inv
            X = PT_list[1]*y_list[2]*y_list[3]
            X = X * lam_inv
        if ze_ind == 2:
            if Z != 0:
                PT1_inv = PT_list[1]*y_list[2]*y_list[3]
                lam_inv = Z/PT1_inv 
            else:
                PT2_inv = PT_list[2]*y_list[1]*y_list[3]
                lam_inv = Y/PT2_inv
            X = PT_list[3]*y_list[1]*y_list[2]
            X = X * lam_inv
        if ze_ind ==3:
            if T != 0:
                PT1_inv = PT_list[1]*y_list[2]*y_list[3]
                lam_inv = T/PT1_inv
            else:
                PT3_inv = PT_list[3]*y_list[1]*y_list[2]
                lam_inv = Y/PT3_inv
            X = PT_list[2]*y_list[1]*y_list[3]
            X = X * lam_inv
        preperm_list = [X, Y, Z, T]
        
        preperm_list[ze_ind], preperm_list[0] = preperm_list[0], preperm_list[ze_ind]
        X, Y, Z, T = preperm_list
        c0, c1, c2, c3 = ThetaCGLDim2.hadamard(X, Y, Z, T)

        return [c0, c1, c2, c3]
    
    def ChainEvaluation_FindIsog(self, null_list, P1_Weier, P2_Weier, AUTO_M, iso_mat):
        P_theta = self.GluingEvaluation_FindIsog(null_list[0], null_list[1], null_list[2], P1_Weier, P2_Weier, AUTO_M)

        coord = P_theta
        for i in range(len(null_list)-3):
            coord = ISOG.Evaluation(null_list[i+3], coord)

        trans_coord = iso_mat * vector(coord)
        return trans_coord