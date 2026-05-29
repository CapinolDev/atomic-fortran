program test_atomic_fortran
    use atomic_types
    use interactions
    implicit none

    type(structure_type) :: system
    type(chain_type)     :: chain_a
    type(residue_type)   :: pos_res, neg_res
    type(atom_type)      :: n_pos, c_neg, o_neg
    
    real(kind=8)         :: com_pos(3), com_neg(3)
    real(kind=8)         :: energy
    real(kind=8), allocatable :: dist_matrix(:,:)
    integer              :: i, j

    print *, "=========================================="
    print *, "   Testing Advanced atomic-fortran Features "
    print *, "=========================================="

    ! -------------------------------------------------------------
    ! 1. BUILD A POSITIVELY CHARGED RESIDUE (e.g., Amine group "LYS")
    ! -------------------------------------------------------------
    pos_res%res_name = "LYS"
    pos_res%res_seq  = 1
    
    ! Nitrogen with a +1.0 elementary charge, mass = 14.007 amu
    n_pos = atom_type(name=" NZ ", element="N", xyz=[0.0_8, 0.0_8, 0.0_8], &
                      charge=1.0_8, mass=14.007_8)
    call pos_res%add_atom(n_pos)

    ! -------------------------------------------------------------
    ! 2. BUILD A NEGATIVELY CHARGED RESIDUE (e.g., Carboxylate "GLU")
    !    We will deliberately build it too close at first
    ! -------------------------------------------------------------
    neg_res%res_name = "GLU"
    neg_res%res_seq  = 2
    
    ! Carbon (mass 12.011) and Oxygen (charge -1.0, mass 15.999)
    c_neg = atom_type(name=" CD ", element="C", xyz=[1.2_8, 0.0_8, 0.0_8], &
                      charge=0.0_8, mass=12.011_8)
    o_neg = atom_type(name=" OE1", element="O", xyz=[1.2_8, 1.2_8, 0.0_8], &
                      charge=-1.0_8, mass=15.999_8)
    
    call neg_res%add_atom(c_neg)
    call neg_res%add_atom(o_neg)

    ! -------------------------------------------------------------
    ! 3. CHECK FOR INITIAL CLASH AND TRANSLATE
    ! -------------------------------------------------------------
    print *, "Checking initial steric clash (Threshold: 2.0 A)..."
    if (check_residue_clash(pos_res, neg_res, 2.0_8)) then
        print *, "-> CLASH DETECTED! Moving GLU residue away along the X-axis..."
        ! Shift the negative residue 4.0 Angstroms down the X axis to fix the clash
        call translate_residue(neg_res, [4.0_8, 0.0_8, 0.0_8])
    end if

    ! Double check clash status after moving
    print *, "Re-checking clash status:", check_residue_clash(pos_res, neg_res, 2.0_8)

    ! -------------------------------------------------------------
    ! 4. CALCULATE BIOPHYSICAL PROPERTIES
    ! -------------------------------------------------------------
    ! Centers of mass
    com_pos = get_center_of_mass(pos_res)
    com_neg = get_center_of_mass(neg_res)
    
    print '(A,3F6.2)', " LYS Center of Mass: ", com_pos
    print '(A,3F6.2)', " GLU Center of Mass: ", com_neg

    ! Electrostatic interaction energy
    energy = get_electrostatic_energy(pos_res, neg_res)
    print '(A,F8.3,A)', " Electrostatic Interaction Energy: ", energy, " kcal/mol"

    ! -------------------------------------------------------------
    ! 5. ASSEMBLE CHAIN AND COMPUTE DISTANCE MATRIX
    ! -------------------------------------------------------------
    chain_a%chain_id = "A"
    call chain_a%add_residue(pos_res)
    call chain_a%add_residue(neg_res)
    
    dist_matrix = get_distance_matrix(chain_a)
    
    print *, "Inter-Residue Distance Matrix (Minimum distances):"
    do i = 1, size(dist_matrix, 1)
        print '(2F8.3)', (dist_matrix(i, j), j=1, size(dist_matrix, 2))
    end do

    ! -------------------------------------------------------------
    ! 6. SAVE TO PDB
    ! -------------------------------------------------------------
    system%title = "Salt Bridge Test System"
    call system%add_chain(chain_a)
    call system%write_pdb("salt_bridge.pdb")
    print *, "Saved finalized coordinates to 'salt_bridge.pdb'."

end program test_atomic_fortran