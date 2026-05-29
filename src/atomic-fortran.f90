module atomic_fortran
  implicit none
  private

  public :: say_hello
contains
  subroutine say_hello
    print *, "Hello, atomic-fortran!"
  end subroutine say_hello
end module atomic_fortran
