from utilities import *
from Theta import *
from Chain import *
from Chain_Adjoint import *
from sage.all import log


def scalar_mult_evaluation(null_list, new_null_pt, P_Weier, AUTO_M, iso_mat):
    '''Inputs several results from the hash process, output the two evaluations of a given point under the endomorphisms.'''
    modelfield = ThetaModel(null_list[-1])
    
    EtimesE_null_point = null_list[0]
    E_null_point,_ = ThetaModel.split(EtimesE_null_point)
    E = modelfield.thetatomontgomery(E_null_point)
    
    E1_null, E2_null = ThetaModel.split(new_null_pt)
    E1 = modelfield.thetatomontgomery(E1_null)
    E2 = modelfield.thetatomontgomery(E2_null)

    ## phi1(P) and phi2(P)
    Eprod_Isog = ISOG(EtimesE_null_point)
    Im_des_0 = Eprod_Isog.ChainEvaluation(null_list, P_Weier, E(0), AUTO_M, iso_mat)
    phi1_des_theta, phi2_des_theta = ThetaModel.split(Im_des_0)
    phi1_PX, phi1_PZ = ThetaModel.theta_point_to_montgomery_point(E1_null, phi1_des_theta)
    phi2_PX, phi2_PZ = ThetaModel.theta_point_to_montgomery_point(E2_null, phi2_des_theta)
    phi1_P_Weier = ThetaModel.to_points(E1, phi1_PX, phi1_PZ)
    phi2_P_Weier = ThetaModel.to_points(E2, phi2_PX, phi2_PZ)

    ## [deg_phi1](P) and [deg_phi2](P)
    E1E2prod_DualIsog = ADJOINT(new_null_pt)
    Im_psi1 = E1E2prod_DualIsog.AdjointChainEvaluation(null_list, E1(0), phi2_P_Weier, AUTO_M, iso_mat)
    deg_phi2_des_theta, _ = ThetaModel.split(Im_psi1)
    deg_phi2X, deg_phi2Z = ThetaModel.theta_point_to_montgomery_point(E_null_point, deg_phi2_des_theta)
    deg_phi2_P = ThetaModel.to_points(E, deg_phi2X, deg_phi2Z)
    
    Im_psi2 = E1E2prod_DualIsog.AdjointChainEvaluation(null_list, phi1_P_Weier, E2(0), AUTO_M, iso_mat)
    deg_phi1_des_theta, _ = ThetaModel.split(Im_psi2)
    deg_phi1X, deg_phi1Z = ThetaModel.theta_point_to_montgomery_point(E_null_point, deg_phi1_des_theta)
    deg_phi1_P = -ThetaModel.to_points(E, deg_phi1X, deg_phi1Z)
    
    return deg_phi1_P, deg_phi2_P

def FindCandidates(null_list, new_null_pt, tor_order, AUTO_M, fin_tran_mat):
    '''
    Given Q = [degf]P, solve x in xP = Q.
    This algorithm outputs all valid candidates of (deg(phi1),deg(phi2)).
    '''
    modelfield = ThetaModel(null_list[-1])
    Startcls = ISOG(null_list[0])
    
    EtimesE_null_point = null_list[0]
    E_null_point,_ = ThetaModel.split(EtimesE_null_point)
    E = modelfield.thetatomontgomery(E_null_point)
    
    E1_null, E2_null = ThetaModel.split(new_null_pt)
    E1 = modelfield.thetatomontgomery(E1_null)
    E2 = modelfield.thetatomontgomery(E2_null)

    Tor1 = compute_point_order_D(E, tor_order, x_start=0)
    Tor2, _ = compute_linearly_independent_point_with_pairing(E, Tor1, tor_order, x_start=0)
    # Weil-pairing constraint

    value_E = Tor2.weil_pairing(Tor1, tor_order)
    
    # phi1P = map((Tor1,identity))[0] and phi2P = map((Tor1,identity))[1]
    phi12P = Startcls.ChainEvaluation(null_list, Tor1, E(0), AUTO_M, fin_tran_mat)
    phi1PX, phi1PZ = ThetaModel.theta_point_to_montgomery_point(E1_null, ThetaModel.split(phi12P)[0])
    phi2PX, phi2PZ = ThetaModel.theta_point_to_montgomery_point(E2_null, ThetaModel.split(phi12P)[1])
    phi1P = ThetaModel.to_points(E1, phi1PX, phi1PZ)
    phi2P = ThetaModel.to_points(E2, phi2PX, phi2PZ)
    
    # phi1Q = map((Tor2,identity))[0] and phi2Q = map((Tor2,identity))[1]
    phi12Q = Startcls.ChainEvaluation(null_list, Tor2, E(0), AUTO_M, fin_tran_mat)
    phi1QX, phi1QZ = ThetaModel.theta_point_to_montgomery_point(E1_null, ThetaModel.split(phi12Q)[0])
    phi2QX, phi2QZ = ThetaModel.theta_point_to_montgomery_point(E2_null, ThetaModel.split(phi12Q)[1])
    phi1Q = ThetaModel.to_points(E1, phi1QX, phi1QZ)
    phi2Q = ThetaModel.to_points(E2, phi2QX, phi2QZ)

    # deg(phi1) mod tor_order
    value1_split = phi1Q.weil_pairing(phi1P, tor_order)
    deg_phi1_mod_tor = log(value1_split, value_E)
    
    # deg(phi2) mod tor_order
    value2_split = phi2Q.weil_pairing(phi2P, tor_order)
    deg_phi2_mod_tor = log(value2_split, value_E)

    ''' So deg\phi_1 = tor_order * k + deg_phi1_mod_tor'''
    randorder = E.base_field().characteristic()
    while True:
        P = E.random_point()
        if P.order() == randorder+1:
            break
    plus_degree = 2 ** (len(null_list)-2)
    degphi1_cand = []
    degphi2_cand = []
    valid_cand = [] 
    phi1P, phi2P = scalar_mult_evaluation(null_list, new_null_pt, P, AUTO_M, fin_tran_mat)
    min_deg_phi1_mod_tor = tor_order - deg_phi1_mod_tor
    min_deg_phi2_mod_tor = tor_order - deg_phi2_mod_tor
    for i in range(0 , plus_degree+1, tor_order):
        if (i + deg_phi1_mod_tor) * P in {phi1P, -phi1P}:
            degphi1_cand.append(i + deg_phi1_mod_tor)
            
        if (i + min_deg_phi1_mod_tor) * P in {phi1P, -phi1P}:
            degphi1_cand.append(i + min_deg_phi1_mod_tor)

    for j in range(0, plus_degree+1, tor_order):
        if (j + deg_phi2_mod_tor) * P in {phi2P, -phi2P}:
            degphi2_cand.append(j + deg_phi2_mod_tor)
        if (j + min_deg_phi2_mod_tor) * P in {phi2P, -phi2P}:
            degphi2_cand.append(j + min_deg_phi2_mod_tor)
    for x in degphi1_cand:
        for y in degphi2_cand:
            if x + y == plus_degree:
                valid_cand.append((x,y))
    print(f"correct phi1P {phi1P}, {-phi1P}")
    print(degphi1_cand)
    print(degphi2_cand)
    return valid_cand

def FindDegree(null_list, new_null_pt, tor_order, AUTO_M, fin_tran_mat):
    '''
    Given Q = [degf]P, solve x in xP = Q.
    '''
    
    modelfield = ThetaModel(null_list[-1])
    Startcls = ISOG(null_list[0])
    
    EtimesE_null_point = null_list[0]
    E_null_point, _ = ThetaModel.split(EtimesE_null_point)
    E = modelfield.thetatomontgomery(E_null_point)
    
    E1_null, E2_null = ThetaModel.split(new_null_pt)
    E1 = modelfield.thetatomontgomery(E1_null)
    E2 = modelfield.thetatomontgomery(E2_null)

    Tor1 = compute_point_order_D(E, tor_order, x_start=0)
    Tor2, _ = compute_linearly_independent_point_with_pairing(E, Tor1, tor_order, x_start=0)
    
    # Weil-pairing constraint
    value_E = Tor2.weil_pairing(Tor1, tor_order)
    
    # phi1P = map((Tor1,identity))[0] and phi2P = map((Tor1,identity))[1]
    phi12P = Startcls.ChainEvaluation(null_list, Tor1, E(0), AUTO_M, fin_tran_mat)
    phi1PX, phi1PZ = ThetaModel.theta_point_to_montgomery_point(E1_null, ThetaModel.split(phi12P)[0])
    phi2PX, phi2PZ = ThetaModel.theta_point_to_montgomery_point(E2_null, ThetaModel.split(phi12P)[1])
    phi1P = ThetaModel.to_points(E1, phi1PX, phi1PZ)
    phi2P = ThetaModel.to_points(E2, phi2PX, phi2PZ)
    
    # phi1Q = map((Tor2,identity))[0] and phi2Q = map((Tor2,identity))[1]
    phi12Q = Startcls.ChainEvaluation(null_list, Tor2, E(0), AUTO_M, fin_tran_mat)
    phi1QX, phi1QZ = ThetaModel.theta_point_to_montgomery_point(E1_null, ThetaModel.split(phi12Q)[0])
    phi1Q = ThetaModel.to_points(E1, phi1QX, phi1QZ)

    # deg(phi1) mod tor_order
    value1_split = phi1Q.weil_pairing(phi1P, tor_order)
    deg_phi1_mod_tor = log(value1_split, value_E)
    
    randorder = E.base_field().characteristic()
    plus_degree = 2 ** (len(null_list)-2)
    
    while True:
        P = E.random_point()
        if P.order() == randorder+1:
            break

    phi1P, phi2P = scalar_mult_evaluation(null_list, new_null_pt, P, AUTO_M, fin_tran_mat)
    min_deg_phi1_mod_tor = tor_order - deg_phi1_mod_tor
    
    for i in range(0 , plus_degree+1, tor_order):
        deg1 = i + deg_phi1_mod_tor
        deg2 = plus_degree - deg1
        if deg1 * P in {phi1P, -phi1P} and deg2 * P in {phi2P, -phi2P}:
            #if (deg1+randorder+1<plus_degree and deg2-randorder-1>0) or (deg1-randorder-1>0 and deg2+randorder+1<plus_degree):
            #    return False
            #else:
            return deg1 * deg2
        mdeg1 = i + min_deg_phi1_mod_tor
        mdeg2 = plus_degree - mdeg1
        if mdeg1 * P in {phi1P, -phi1P} and mdeg2 * P in {phi2P, -phi2P}:
            #if (deg1+randorder+1<plus_degree and deg2-randorder-1>0) or (deg1-randorder-1>0 and deg2+randorder+1<plus_degree):
            #    return False
            #else:
            return mdeg1 * mdeg2
