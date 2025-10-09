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

    logical :: compiled_with_openmp = .false.
    type(key_type) :: k
    integer(int32), allocatable :: ikey(:)

    class(*), allocatable :: any_value
    complex :: value
    logical :: found
    type(key_type), allocatable :: keys(:)

    print *, stdlib_version_string

    ! Get all gates (mandatory)
    call init_gates()

    ! Check if openMP was used
    !$ compiled_with_openmp = .true.
    if (compiled_with_openmp) then 
        write(*,*) 'OpenMP used...'
    else
        write(*,*) 'Openmp not used...'
    end if


    do i = 0, 9
        call add_gate(stv, t_gate((/0/), H))
    end do
    !call add_gate(stv, t_gate((/0/), H))
    !call add_gate(stv, t_gate((/0, 2/), CNOT))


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
            print '(B32.32)', ikey
            !print *, keys(i)%value, i
            print *, 'Amplitude :', value
        end if
    end do
    deallocate(ikey)
    deallocate(stv%amplitudes_map)
    deallocate(keys)

end program test_hashmap