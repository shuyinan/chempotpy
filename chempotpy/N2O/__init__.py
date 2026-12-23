'''
N2O
'''
import numpy as np
import sys

def intro():

    print("""
    SHORT List of potential energy surfaces for N2O:
    P: potential energy, G: Gradient, D: Nonadiabatic coupling vector 
    This is listed at the end of description to show the availability.
    For example: P/G means both potential energy and gradient are available. 

    Single-State Surfaces:
    ===using unified N2, O2, and NO pairwise potentials developed by Z. Varga
    1.  N2O_3Ap_ZV:          single-state surface of N2O, triplet, A' symmetry ground state,      P/G
    2.  N2O_3App_ZV:         single-state surface of N2O, triplet, A'' symmetry ground state,     P/G

    Single-State Surfaces:
    1.  N2O_3Ap_PIP:         single-state surface of N2O, triplet, A' symmetry ground state,      P/G
    2.  N2O_3App_PIP:        single-state surface of N2O, triplet, A'' symmetry ground state,     P/G

    Multi-State Surfaces:
    M1. N2O_13_1Ap_2025      multi-state surface of N2O, singlet, A' symmetry 1-13 state,         P/G
    M2. N2O_11_1App_2025     multi-state surface of N2O, singlet, A'' symmetry 1-11 state,        P/G
    M3. N2O_13_1Ap_2026      multi-state surface of N2O, singlet, A' symmetry 1-13 state,         P/G
    M4. N2O_11_1App_2026     multi-state surface of N2O, singlet, A'' symmetry 1-11 state,        P/G

    Used for Asymptotically Extended Dynamics:
    A1. N2O_13_1Ap_AE_2025   multi-state surface of N2O, singlet, A' symmetry 1-13 state,         P/G       
    A2. N2O_11_1App_AE_2025  multi-state surface of N2O, singlet, A'' symmetry 1-11 state,        P/G
    A3. N2O_13_1Ap_AE_2026   multi-state surface of N2O, singlet, A' symmetry 1-13 state,         P/G 
    A4. N2O_11_1App_AE_2026  multi-state surface of N2O, singlet, A'' symmetry 1-11 state,        P/G

        """)

    return

def intro_detail():

    print("""
    DETAILED List of potential energy surfaces for N2O:
    LEP: London–Eyring–Polanyi function
    VBMM: valence bond molecular mechanics
    PIP: permutationally invariant polynomials
    PIP-NN: permutationally invariant polynomials followed by neural network 
    DDNN: diabatization by deep neural network 

    Single-State Surfaces:
    ===using unified N2, O2, and NO pairwise potentials developed by Z. Varga 
    1.  N2O_3Ap_ZV:          single-state surface of N2O, triplet, A' symmetry ground state,
                             availability: potential energy, gradient
                             functional form: PIP
                             corresponding surface in POTLIB: N2O_3Ap_MB-PIP-MEG2.f90
                             ref: W. Lin, Z. Varga, G. Song, Y. Paukku, and D. G. Truhlar,
                                  "Potential Energy Surfaces for the N2(X 1Σ) + O(3P) → NO(X 2Π)
                                  + N(4S) Reaction",
                                  J. Chem. Phys. 144, 024309 (2016).
    ============================================================================================
    2.  N2O_3App_ZV:         single-state surface of N2O, triplet, A'' symmetry ground state,
                             availability: potential energy, gradient
                             functional form: PIP
                             corresponding surface in POTLIB: N2O_3App_MB-PIP-MEG2.f90
                             ref: W. Lin, Z. Varga, G. Song, Y. Paukku, and D. G. Truhlar,
                                  "Potential Energy Surfaces for the N2(X 1Σ) + O(3P) → NO(X 2Π)
                                  + N(4S) Reaction",
                                  J. Chem. Phys. 144, 024309 (2016).

    Single-State Surfaces:
    1.  N2O_3Ap_PIP:         single-state surface of N2O, triplet, A' symmetry ground state,
                             availability: potential energy, gradient
                             functional form: PIP
                             corresponding surface in POTLIB: PES_N2O_3Ap_umn_v1.f90
                             ref: W. Lin, Z. Varga, G. Song, Y. Paukku, and D. G. Truhlar,
                                  "Potential Energy Surfaces for the N2(X 1Σ) + O(3P) → NO(X 2Π)
                                  + N(4S) Reaction",
                                  J. Chem. Phys. 144, 024309 (2016).
    ============================================================================================
    2.  N2O_3App_PIP:        single-state surface of N2O, triplet, A'' symmetry ground state,
                             availability: potential energy, gradient
                             functional form: PIP
                             corresponding surface in POTLIB: PES_N2O_3App_umn_v1.f90
                             ref: W. Lin, Z. Varga, G. Song, Y. Paukku, and D. G. Truhlar,
                                  "Potential Energy Surfaces for the N2(X 1Σ) + O(3P) → NO(X 2Π)
                                  + N(4S) Reaction",
                                  J. Chem. Phys. 144, 024309 (2016).

    Multi-State Surfaces:
    1.  N2O_13_1Ap_2025:     multi-state surface of N2O, singlet, A' symmetry 1-13 state,
                             availability: potential energy, gradient,
                             functional form: PM-CDNN
                             corresponding surface in POTLIB: N/A
                             ref: Q. Meng, Y. Shu, Z. Varga, D. Zhang, D. G. Truhlar,
                                  "Automated Learning of a Dense Manifold of Electronic States
                                  and Electronic Energy Transfer and Reactions in Singlet O
                                  O Collisions with N2",
                                  Research 9, 0992 (2026).
    ============================================================================================
    2.  N2O_11_1App_2025:    multi-state surface of N2O, singlet, A'' symmetry 1-11 state,
                             availability: potential energy, gradient,
                             functional form: PM-CDNN
                             corresponding surface in POTLIB: N/A
                             ref: Q. Meng, Y. Shu, Z. Varga, D. Zhang, D. G. Truhlar,
                                  "Dynamics of Electronically Inelastic and Reactive Collisions 
                                  of O(1D) with N2 Based on Machine-Learned Coupled Potential 
                                  Energy Surfaces",
                                  J. Chem. Theory Comput. 10 4908 (2026)
    ============================================================================================
    3.  N2O_13_1Ap_2026:     multi-state surface of N2O, singlet, A' symmetry 1-13 state,
                             availability: potential energy, gradient,
                             functional form: PM-CDNN
                             corresponding surface in POTLIB: N/A
                             ref: Q. Meng, Y. Shu, Z. Varga, D. Zhang, D. G. Truhlar,
                                  "Automated Learning of a Dense Manifold of Electronic States
                                  and Electronic Energy Transfer and Reactions in Singlet O
                                  O Collisions with N2",
                                  Research 9, 0992 (2026).
    ============================================================================================
    4.  N2O_11_1App_2026:    multi-state surface of N2O, singlet, A'' symmetry 1-11 state,
                             availability: potential energy, gradient,
                             functional form: PM-CDNN
                             corresponding surface in POTLIB: N/A
                             ref: Q. Meng, Y. Shu, Z. Varga, D. Zhang, D. G. Truhlar,
                                  "Dynamics of Electronically Inelastic and Reactive Collisions
                                  of O(1D) with N2 Based on Machine-Learned Coupled Potential
                                  Energy Surfaces",
                                  J. Chem. Theory Comput. 10 4908 (2026)


    Used for Asymptotically Extended Dynamics:
    1. N2O_13_1Ap_AE_2025:   multi-state surface of N2O, singlet, A' symmetry 1-13 state,
                             availability: potential energy, gradient,
                             functional form: PM-CDNN
                             corresponding surface in POTLIB: N/A
                             ref: Q. Meng, Y. Shu, Z. Varga, D. Zhang, D. G. Truhlar,
                                  "Automated Learning of a Dense Manifold of Electronic States
                                  and Electronic Energy Transfer and Reactions in Singlet O
                                  O Collisions with N2",
                                  Research 9, 0992 (2026).
    ============================================================================================
    2. N2O_11_1App_AE_2025:  multi-state surface of N2O, singlet, A'' symmetry 1-11 state,
                             availability: potential energy, gradient,
                             functional form: PM-CDNN
                             corresponding surface in POTLIB: N/A
                             ref: Q. Meng, Y. Shu, Z. Varga, D. Zhang, D. G. Truhlar,
                                  "Dynamics of Electronically Inelastic and Reactive Collisions 
                                  of O(1D) with N2 Based on Machine-Learned Coupled Potential 
                                  Energy Surfaces",
                                  J. Chem. Theory Comput. 10 4908 (2026)
    ============================================================================================
    3. N2O_13_1Ap_AE_2026:   multi-state surface of N2O, singlet, A' symmetry 1-13 state,
                             availability: potential energy, gradient,
                             functional form: PM-CDNN
                             corresponding surface in POTLIB: N/A
                             ref: Q. Meng, Y. Shu, Z. Varga, D. Zhang, D. G. Truhlar,
                                  "Automated Learning of a Dense Manifold of Electronic States
                                  and Electronic Energy Transfer and Reactions in Singlet O
                                  O Collisions with N2",
                                  Research 9, 0992 (2026).
    ============================================================================================
    4. N2O_11_1App_AE_2026:  multi-state surface of N2O, singlet, A'' symmetry 1-11 state,
                             availability: potential energy, gradient,
                             functional form: PM-CDNN
                             corresponding surface in POTLIB: N/A
                             ref: Q. Meng, Y. Shu, Z. Varga, D. Zhang, D. G. Truhlar,
                                  "Dynamics of Electronically Inelastic and Reactive Collisions 
                                  of O(1D) with N2 Based on Machine-Learned Coupled Potential 
                                  Energy Surfaces",
                                  J. Chem. Theory Comput. 10 4908 (2026)

        """)


    return

def check(system, surface, geom):

    n_oxygen=0
    n_nitrogen=0
    natoms=len(geom)

    if natoms!=3:
        print("number of atoms not equal 3 for N2O system")
        sys.exit()
    else:
        for iatom in range(natoms):
            if (geom[iatom][0]=='O'):
                n_oxygen=n_oxygen+1
            elif (geom[iatom][0]=='N'):
                 n_nitrogen=n_nitrogen+1
        if n_oxygen!=1:
            print("number of Oxygen atoms not equal 1 for N2O system")
            sys.exit()
        if n_nitrogen!=2:
            print("number of Nitrogen atoms not equal 2 for N2O system")
            sys.exit()

    xyz=np.zeros((natoms,3))

    rank=np.copy(geom)
    for iatom in range(natoms):
        rank[iatom][1]=int(iatom)

    #for N2O_3Ap_ZV, N2O_3App_ZV, N2O_3Ap_PIP, N2O_3App_PIP: input Cartesian should in order of ONN
    if surface=='N2O_3Ap_ZV' or surface=='N2O_3App_ZV' or surface=='N2O_3Ap_PIP' or surface=='N2O_3App_PIP':
        geom_ordered=sorted(geom, key=lambda x: (x[0], x[1]),reverse=True)
        rank_ordered=sorted(rank, key=lambda x: (x[0], x[1]),reverse=True)
        for iatom in range(natoms):
            for idir in range(3):
                xyz[iatom][idir]=geom_ordered[iatom][idir+1]

    #for N2O_13_1Ap_2025: input Cartesian should in order of NNO
    if surface=='N2O_13_1Ap_2025' or 'N2O_13_1Ap_2025_AE' or 'N2O_11_1App_2025' or 'N2O_11_1App_AE_2025_AE' or 'N2O_13_1Ap_2026' or 'N2O_13_1Ap_2026_AE':
        geom_ordered=sorted(geom, key=lambda x: ("N", "O").index(x[0]))
        rank_ordered=sorted(rank, key=lambda x: ("N", "O").index(x[0]))
        for iatom in range(natoms):
            for idir in range(3):
                xyz[iatom][idir]=geom_ordered[iatom][idir+1]

    return xyz, rank_ordered

def reverse_order(v, g, d, geom, rank_ordered):

    natoms=len(geom)
    nstates=len(v)
    v_ro=np.zeros((nstates))
    g_ro=np.zeros((nstates,natoms,3))
    d_ro=np.zeros((nstates,nstates,natoms,3))

    v_ro = v
    for istate in range(nstates):
        for iatom in range(natoms):
            for idir in range(3):
                g_ro[istate][int(rank_ordered[iatom][1])][idir]=g[istate][iatom][idir]

    for istate in range(nstates):
        for jstate in range(nstates):
            for iatom in range(natoms):
                for idir in range(3):
                    d_ro[istate][jstate][int(rank_ordered[iatom][1])][idir]=d[istate][jstate][iatom][idir]


    return v_ro, g_ro, d_ro

def reverse_order_dpem(u, ug, geom, rank_ordered):

    natoms=len(geom)
    nstates=len(u)
    u_ro=np.zeros((nstates,nstates))
    ug_ro=np.zeros((nstates,nstates,natoms,3))

    u_ro = u

    for istate in range(nstates):
        for jstate in range(nstates):
            for iatom in range(natoms):
                for idir in range(3):
                    ug_ro[istate][jstate][int(rank_ordered[iatom][1])][idir]=ug[istate][jstate][iatom][idir]


    return u_ro, ug_ro
