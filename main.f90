program test_hashmap
    use m_statevec
    use m_gate
    use stdlib_hashmaps, only: chaining_hashmap_type, open_hashmap_type
    use stdlib_hashmap_wrappers, only: fnv_1a_hasher, key_type, set, get
    use iso_fortran_env, only: int32
    use stdlib_version, only: stdlib_version_string
    !implicit none

    integer :: i
    type(t_statevec) :: stv
    type(t_base_gate) :: XBaseGate, YBaseGate, HBaseGate, CNOTBaseGate

    logical :: compiled_with_openmp = .false.
    type(key_type) :: k
    integer(int32), allocatable :: ikey(:)

    class(*), allocatable :: any_value
    complex :: value
    logical :: found
    type(key_type), allocatable :: keys(:)


    !$ compiled_with_openmp = .true.

    if (compiled_with_openmp) then 
        write(*,*) 'OpenMP used...'
    else
        write(*,*) 'Openmp not used...'
    end if

    XBaseGate = make_gate("X", &
        reshape([cmplx(0, 0), cmplx(1, 0), &
        cmplx(1, 0), cmplx(0, 0)], [2, 2]))

    YBaseGate = make_gate("Y", &
        reshape([cmplx(0, 0), cmplx(0, -1), &
        cmplx(0, 1), cmplx(0, 0)], [2, 2]))

    HBaseGate = make_gate("H", &
        reshape([cmplx(inv_sqrt2, 0), cmplx(inv_sqrt2, 0), &
        cmplx(inv_sqrt2, 0), cmplx(-inv_sqrt2, 0)], [2,2]))

    CNOTBaseGate = make_gate("CNOT", &
        reshape([cmplx(1, 0), cmplx(0, 0), cmplx(0, 0), cmplx(0, 0), &
        cmplx(0, 0), cmplx(1, 0), cmplx(0, 0), cmplx(0, 0), &
        cmplx(0, 0), cmplx(0, 0), cmplx(0, 0), cmplx(1, 0), &
        cmplx(0, 0), cmplx(0, 0), cmplx(1, 0), cmplx(0, 0)], &
        [4, 4]))

    do i = 0, 12
        call add_gate(stv, t_gate((/i/), HBaseGate))
    end do

    !call add_gate(stv, t_gate((/31/), HBaseGate))

    allocate(stv%amplitudes_map)
    call stv%amplitudes_map%init(hasher=fnv_1a_hasher)
    call set(k, (/0/))
    call stv%amplitudes_map%map_entry(k, cmplx(1, 0))

    call compute_stv(stv)

    call stv%amplitudes_map%get_all_keys(keys)
    print *, 'Final statevector:', size(keys)
    do i = 1, size(keys)
        call stv%amplitudes_map%get_other_data(keys(i), any_value, found)
        if (found) then
            select type(any_value)
                type is (complex)
                    value = any_value
                class default
            end select
            call get(keys(i), ikey)
            !print '(B32.32)', ikey
            !print *, keys(i)%value, i
            !print *, 'Amplitude :', value
        end if
    end do

    print *, stdlib_version_string
    deallocate(ikey)
    deallocate(stv%amplitudes_map)
    deallocate(keys)

end program test_hashmap