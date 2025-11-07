from Chain_Adjoint import ADJOINT
from Chain import ISOG
from FindSplitting import *
from utilities import *
from Theta import ThetaModel, index_list, Level4_even_square
from sage.all import Matrix

def ExtractIsogeny(null_list, new_null_pt, P_Weier, iso_mat):
    
    modelfield = ThetaModel(null_list[-1])
    
    E1E2_null_point = null_list[0]
    E1_null, E2_null = ThetaModel.split(E1E2_null_point)
    #E1 = modelfield.thetatomontgomery(E1_null)
    E2 = modelfield.thetatomontgomery(E2_null)
    
    Fp2 = E2.base_field()
    i = Fp2.gen()
    AUTO_M = Matrix(Fp2, 4, 4, [1, i, 1, i, 1, -i, -1, i, 1, i, -1, -i, -1, i, -1, i]).inverse()
    
    E3_null, E4_null = ThetaModel.split(new_null_pt)
    E3 = modelfield.thetatomontgomery(E3_null)
    E4 = modelfield.thetatomontgomery(E4_null)

    ## phi1(P)
    Eprod_Isog = ISOG(E1E2_null_point)
    Im_des_0 = Eprod_Isog.ChainEvaluation_FindIsog(null_list, P_Weier, E2(0), AUTO_M, iso_mat)
    phi1_des_theta, _ = ThetaModel.split(Im_des_0)
    phi1_PX, phi1_PZ = ThetaModel.theta_point_to_montgomery_point(E3_null, phi1_des_theta)
    phi1_P_Weier = ThetaModel.to_points(E3, phi1_PX, phi1_PZ)
    ## psi2(phi1(P))
    E1E2prod_DualIsog = ADJOINT(new_null_pt)
    Im_psi2 = E1E2prod_DualIsog.AdjointChainEvaluation(null_list, phi1_P_Weier, E4(0), AUTO_M, iso_mat)
    _, psi2_phi1_des_theta = ThetaModel.split(Im_psi2)
    psi2_phi1X, psi2_phi1Z = ThetaModel.theta_point_to_montgomery_point(E2_null, psi2_phi1_des_theta)
    psi2_phi1_des = -ThetaModel.to_points(E2, psi2_phi1X, psi2_phi1Z)
    
    return psi2_phi1_des

def FindIsogeny(E1, E2, P):
    
    # Find a splitting
    null_list = FindSplitting(E1, E2)
    if null_list is None:
        raise ValueError("Try again!")
    
    # To the product theta structure of E3*E4.
    E3E4_null = null_list[-1]
    last_level_4 = Level4_even_square(E3E4_null)
    zero_position = last_level_4.index(0)
    zero_position_index = index_list[zero_position]
    last_theta_model = ThetaModel(last_level_4)
    
    auto_to_product_theta, E3E4_null_product_theta = last_theta_model.AutoToProdTheta(E3E4_null,zero_position_index)
    
    image = ExtractIsogeny(null_list, E3E4_null_product_theta, P, auto_to_product_theta)
  
    return null_list, image

def FindSmallIsogeny(E1, E2, P, N=10, randomize=0):
    
    null_list, _ = FindSmallSplitting(E1, E2, N, randomize)
    if null_list is None:
        raise ValueError("Try again!")
    
    E3E4_null = null_list[-1]
    last_level_4 = Level4_even_square(E3E4_null)
    zero_position = last_level_4.index(0)
    zero_position_index = index_list[zero_position]
    
    last_theta_model = ThetaModel(E3E4_null)
    automorphism_to_product, E3E4_null_product = last_theta_model.AutoToProdTheta(E3E4_null, zero_position_index)
    
    image = ExtractIsogeny(null_list, E3E4_null_product, P, automorphism_to_product)
    return null_list, image