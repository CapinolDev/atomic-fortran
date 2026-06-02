program number_of_atoms
    use atomic_types
    use interactions
    implicit none

    type(structure_type) :: imported_system
    integer :: n_chains, n_residues, n_atoms_in_residue, n_atoms_total
    integer :: ix, iy
    integer :: n_oxygen = 0, n_carbon = 0, n_nitrogen = 0, n_sulphur = 0
    character(len=4) :: currElement

    call imported_system%read_pdb("7DB6.pdb")
    
    
    if (allocated(imported_system%chains)) then
        n_atoms_total = 0
        n_chains = size(imported_system%chains)
        print *, "Successfully imported PDB!"
        print *, "Title: ", trim(imported_system%title)
        print *, "Number of Chains found: ", n_chains
        
        if (allocated(imported_system%chains(1)%residues)) then
            n_residues = size(imported_system%chains(1)%residues)
            print *, "Number of Residues in Chain 1: ", n_residues
            do ix = 1, n_residues
            n_atoms_in_residue = size(imported_system%chains(1)%residues(ix)%atoms)
            do iy = 1, n_atoms_in_residue
                currElement = imported_system%chains(1)%residues(ix)%atoms(n_atoms_in_residue)%element
                select case(trim(adjustl(currElement)))
                case ('O')
                    n_oxygen = n_oxygen + 1
                case ('C')
                    n_carbon = n_carbon + 1
                case('N')
                    n_nitrogen = n_nitrogen + 1
                case('S')
                    n_sulphur = n_sulphur + 1
                case  default
                    print*, trim(adjustl(currElement))
                end select 
                n_atoms_total = n_atoms_total + 1
            end do
            end do
        end if
    else
        print *, "Failed to load system or system was empty."
    end if
    write(*,'(A,I0)') 'Number of oxygen atoms: ',n_oxygen
    write(*,'(A,I0)') 'Number of carbon atoms: ',n_carbon
    write(*,'(A,I0)') 'Number of nitrogen atoms: ',n_nitrogen
    write(*,'(A,I0)') 'Number of suplhur atoms: ',n_sulphur
    write(*,'(A,I0)') 'Number of atoms: ',n_atoms_total
    
end program number_of_atoms