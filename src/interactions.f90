module interactions
    use atomic_types
    implicit none
    private
    public :: get_atom_distance, check_residue_clash, get_residue_center, translate_residue, &
     get_distance_matrix, get_center_of_mass,get_electrostatic_energy

contains

    real(kind=8) function get_atom_distance(a1, a2)
        type(atom_type), intent(in) :: a1, a2
        get_atom_distance = sqrt(sum((a1%xyz - a2%xyz)**2))
    end function get_atom_distance

    logical function check_residue_clash(res1, res2, threshold)
        type(residue_type), intent(in) :: res1, res2
        real(kind=8), intent(in)        :: threshold 
        
        integer :: i, j
        real(kind=8) :: dist

        check_residue_clash = .false.
        
        if (.not. allocated(res1%atoms) .or. .not. allocated(res2%atoms)) return

        do i = 1, size(res1%atoms)
            do j = 1, size(res2%atoms)
                dist = get_atom_distance(res1%atoms(i), res2%atoms(j))
                if (dist < threshold) then
                    check_residue_clash = .true.
                    return 
                end if
            end do
        end do
    end function check_residue_clash

    function get_residue_center(res) result(center)
        type(residue_type), intent(in) :: res
        real(kind=8) :: center(3)
        integer :: i, n

        center = 0.0_8
        if (.not. allocated(res%atoms)) return
        
        n = size(res%atoms)
        do i = 1, n
            center = center + res%atoms(i)%xyz
        end do
        center = center / real(n, 8)
    end function get_residue_center

    subroutine translate_residue(res, vector)
        type(residue_type), intent(inout) :: res
        real(kind=8), intent(in)          :: vector(3)
        integer :: i

        if (.not. allocated(res%atoms)) return
        do i = 1, size(res%atoms)
            res%atoms(i)%xyz = res%atoms(i)%xyz + vector
        end do
    end subroutine translate_residue

    function get_distance_matrix(chain) result(matrix)
        type(chain_type), intent(in) :: chain
        real(kind=8), allocatable    :: matrix(:,:)
        
        integer :: n_res, i, j, k, l
        real(kind=8) :: min_dist, current_dist
        
        if (.not. allocated(chain%residues)) return
        n_res = size(chain%residues)
        allocate(matrix(n_res, n_res))
        matrix = 0.0_8

        do i = 1, n_res
            do j = i, n_res
                if (i == j) then
                    matrix(i, j) = 0.0_8
                    cycle
                end if
                
                min_dist = 99999.0_8
                if (allocated(chain%residues(i)%atoms) .and. allocated(chain%residues(j)%atoms)) then
                    do k = 1, size(chain%residues(i)%atoms)
                        do l = 1, size(chain%residues(j)%atoms)
                            current_dist = get_atom_distance(chain%residues(i)%atoms(k), chain%residues(j)%atoms(l))
                            if (current_dist < min_dist) min_dist = current_dist
                        end do
                    end do
                end if
                
                matrix(i, j) = min_dist
                matrix(j, i) = min_dist
            end do
        end do
    end function get_distance_matrix

    real(kind=8) function get_electrostatic_energy(res1, res2)
        type(residue_type), intent(in) :: res1, res2
        integer :: i, j
        real(kind=8) :: r
        
        real(kind=8), parameter :: COULOMB_CONSTANT = 332.0636_8 

        get_electrostatic_energy = 0.0_8
        if (.not. allocated(res1%atoms) .or. .not. allocated(res2%atoms)) return

        do i = 1, size(res1%atoms)
            do j = 1, size(res2%atoms)
                r = get_atom_distance(res1%atoms(i), res2%atoms(j))
                
                if (r > 0.1_8) then
                    get_electrostatic_energy = get_electrostatic_energy + &
                        (res1%atoms(i)%charge * res2%atoms(j)%charge) / r
                end if
            end do
        end do
        
        get_electrostatic_energy = get_electrostatic_energy * COULOMB_CONSTANT
    end function get_electrostatic_energy

    function get_center_of_mass(res) result(com)
        type(residue_type), intent(in) :: res
        real(kind=8) :: com(3)
        integer :: i
        real(kind=8) :: total_mass

        com = 0.0_8
        total_mass = 0.0_8
        if (.not. allocated(res%atoms)) return
        
        do i = 1, size(res%atoms)
            com = com + (res%atoms(i)%xyz * res%atoms(i)%mass)
            total_mass = total_mass + res%atoms(i)%mass
        end do
        
        if (total_mass > 0.0_8) then
            com = com / total_mass
        end if
    end function get_center_of_mass

   
end module interactions