from Chain_Adjoint import ADJOINT
from Chain import ISOG
from utilities import *
from FindSplitting import *
from Theta import ThetaModel, index_list, Level4_even_square
from sage.all import Matrix

def ExtractEndomorphism(null_list, new_null_pt, P_Weier, iso_mat):
    '''Inputs several results from the hash process, output the two evaluations of a given point under the endomorphism.'''
    
    modelfield = ThetaModel(null_list[-1])
    
    EtimesE_null_point = null_list[0]
    _, E_null_point = ThetaModel.split(EtimesE_null_point)
    E = modelfield.thetatomontgomery(E_null_point)
        
    Fp2 = E.base_field()
    i = Fp2.gen()
    AUTO_M = Matrix(Fp2, 4, 4, [1, i, 1, i, 1, -i, -1, i, 1, i, -1, -i, -1, i, -1, i]).inverse()
    
    E1_null, E2_null = ThetaModel.split(new_null_pt)
    E1 = modelfield.thetatomontgomery(E1_null)
    E2 = modelfield.thetatomontgomery(E2_null)

    ## phi1(P)
    Eprod_Isog = ISOG(EtimesE_null_point)
    Im_des_0 = Eprod_Isog.ChainEvaluation(null_list, P_Weier, E(0), AUTO_M, iso_mat)
    phi1_des_theta, _ = ThetaModel.split(Im_des_0)
    phi1_PX, phi1_PZ = ThetaModel.theta_point_to_montgomery_point(E1_null, phi1_des_theta)
    phi1_P_Weier = ThetaModel.to_points(E1, phi1_PX, phi1_PZ)
    ## psi2(phi1(P))
    E1E2prod_DualIsog = ADJOINT(new_null_pt)
    Im_psi2 = E1E2prod_DualIsog.AdjointChainEvaluation(null_list, phi1_P_Weier, E2(0), AUTO_M, iso_mat)
    _, psi2_phi1_des_theta = ThetaModel.split(Im_psi2)
    psi2_phi1X, psi2_phi1Z = ThetaModel.theta_point_to_montgomery_point(E_null_point, psi2_phi1_des_theta)
    psi2_phi1_des = -ThetaModel.to_points(E, psi2_phi1X, psi2_phi1Z)
    
    return psi2_phi1_des


def FindEndomorphism(E_start, P):
    '''The final algorithm, inputs a supersingular elliptic curve, and a point on it. Output the evaluation under the endomorphism.'''
    
    # Find a splitting.
    null_list = FindSplitting(E_start, E_start)
    if null_list is None:
        raise ValueError("Try again!")
    
    # To the product theta structure of E1*E2. 
    E1E2_null = null_list[-1]
    last_level4 = Level4_even_square(E1E2_null)
    zero_position = last_level4.index(0)
    zero_position_index = index_list[zero_position]

    
    last_theta_model = ThetaModel(E1E2_null)
    auto_to_product_theta, E1E2_null_product_theta = last_theta_model.AutoToProdTheta(E1E2_null,zero_position_index)
  
    image = ExtractEndomorphism(null_list, E1E2_null_product_theta, P, auto_to_product_theta)
  
    return null_list, image


def FindSmallEndomorphism(E_start, P, N=10, randomize=0):
    
    null_list, _ = FindSmallSplitting(E_start, E_start, N, randomize)
    if null_list is None:
        raise ValueError("Try again!")
    
    E1E2_null = null_list[-1]
    last_level4 = Level4_even_square(E1E2_null)
    zero_position = last_level4.index(0)
    zero_position_index = index_list[zero_position]

    last_theta_model = ThetaModel(E1E2_null)
    auto_to_product_theta, E1E2_null_product_theta = last_theta_model.AutoToProdTheta(E1E2_null,zero_position_index)
  
    image = ExtractEndomorphism(null_list, E1E2_null_product_theta, P, auto_to_product_theta)
  
    return null_list, image