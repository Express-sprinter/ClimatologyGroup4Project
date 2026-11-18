module fsml_project
  implicit none
  private

  public :: say_hello
contains
  subroutine say_hello
    print *, "Hello, fsml_project!"
  end subroutine say_hello
end module fsml_project
