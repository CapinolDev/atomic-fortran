program test_reader
    use atomic_types
    use interactions
    implicit none

    type(structure_type) :: imported_system
    integer :: n_chains, n_residues

    print *, "Testing PDB Reader..."
    
    
    call imported_system%read_pdb("salt_bridge.pdb")
    
    
    if (allocated(imported_system%chains)) then
        n_chains = size(imported_system%chains)
        print *, "Successfully imported PDB!"
        print *, "Title: ", trim(imported_system%title)
        print *, "Number of Chains found: ", n_chains
        
        if (allocated(imported_system%chains(1)%residues)) then
            n_residues = size(imported_system%chains(1)%residues)
            print *, "Number of Residues in Chain 1: ", n_residues
        end if
    else
        print *, "Failed to load system or system was empty."
    end if

    
    print *, "Moving entire first residue slightly..."
    call translate_residue(imported_system%chains(1)%residues(1), [1.0_8, 1.0_8, 1.0_8])

    
    call imported_system%write_pdb("modified_system.pdb")
    print *, "Saved back to 'modified_system.pdb'."

end program test_reader