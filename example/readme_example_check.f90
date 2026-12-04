!> Stops with an error when the Fortran code block in README.md is not a
!> contiguous run of lines of example/simple_poisson/simple_poisson.f90, so the
!> README cannot drift from the program that the documentation build runs.
!> It runs from the repository root or from build/doc-media.
program readme_example_check
    implicit none

    character(len=256), allocatable :: readme(:), source(:)
    character(len=:), allocatable :: root
    integer :: first, last, offset, i
    logical :: found

    root = repository_root()
    call read_lines(root//"README.md", readme)
    call read_lines(root//"example/simple_poisson/simple_poisson.f90", source)

    first = 0
    do i = 1, size(readme)
        if (trim(readme(i)) == "```fortran") then
            first = i + 1
            exit
        end if
    end do
    if (first == 0) error stop "README.md has no Fortran code block"
    last = first
    do while (trim(readme(last)) /= "```")
        last = last + 1
        if (last > size(readme)) error stop "README.md code block is not closed"
    end do
    last = last - 1

    found = .false.
    do offset = 0, size(source) - (last - first + 1)
        found = .true.
        do i = first, last
            if (trim(adjustl(readme(i))) /= &
                trim(adjustl(source(offset + i - first + 1)))) then
                found = .false.
                exit
            end if
        end do
        if (found) exit
    end do
    if (.not. found) error stop &
        "README.md code block differs from example/simple_poisson/simple_poisson.f90"
    print '(a, i0, a)', "README.md example matches simple_poisson.f90 (", &
        last - first + 1, " lines)"

contains

    function repository_root() result(path)
        character(len=:), allocatable :: path
        logical :: exists

        inquire (file="example/simple_poisson/simple_poisson.f90", exist=exists)
        if (exists) then
            path = ""
            return
        end if
        inquire (file="../../example/simple_poisson/simple_poisson.f90", &
            exist=exists)
        if (.not. exists) error stop "cannot find the repository root"
        path = "../../"
    end function repository_root

    subroutine read_lines(path, lines)
        character(len=*), intent(in) :: path
        character(len=256), allocatable, intent(out) :: lines(:)
        character(len=256) :: line
        integer :: unit, status, n

        open (newunit=unit, file=path, status="old", action="read")
        n = 0
        do
            read (unit, '(a)', iostat=status) line
            if (status /= 0) exit
            n = n + 1
        end do
        allocate (lines(n))
        rewind (unit)
        do n = 1, size(lines)
            read (unit, '(a)') lines(n)
        end do
        close (unit)
    end subroutine read_lines

end program readme_example_check
