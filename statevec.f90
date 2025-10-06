module m_statevec
    use m_gate
    use stdlib_hashmaps, only: chaining_hashmap_type, open_hashmap_type
    use stdlib_hashmap_wrappers, only: fnv_1a_hasher, key_type, set, get
    use iso_fortran_env, only: int32
    implicit none

    type :: t_statevec
        ! Basically a circuit
        type(t_gate), allocatable :: gates(:)
        integer :: last_gate_placed = 1
        ! The statevector
        type(open_hashmap_type), allocatable :: amplitudes_map
        type(key_type) :: key
        complex :: value
    end type

    contains
        
        ! probably better ways to do this but it's not the focus
        subroutine add_gate(stv, gate)
            type(t_statevec) :: stv
            type(t_gate), intent(in) :: gate
            type(t_gate), dimension(:), allocatable :: tmp
            integer :: capacity

            if (.not. allocated(stv%gates)) then
                allocate(stv%gates(1))
                stv%gates(stv%last_gate_placed) = gate
                return
            endif 

            capacity = size(stv%gates)

            if (stv%last_gate_placed == capacity) then
                allocate(tmp(capacity * 4))
                tmp(:capacity) = stv%gates
                deallocate(stv%gates)
                call move_alloc(tmp, stv%gates)
            endif 

            stv%last_gate_placed = stv%last_gate_placed + 1
            stv%gates(stv%last_gate_placed) = gate

        end subroutine

        subroutine compute_stv(stv)
            type(t_statevec) :: stv
            type(t_gate) :: gate
            integer(int32) :: i, j, k, s_idxs
            integer(int32), dimension(:), allocatable:: idxs
            complex, dimension(:), allocatable :: amps, new_amps

            type(open_hashmap_type), allocatable :: after_compute
            type(key_type), allocatable :: keys(:)
            class(*), allocatable :: any_value
            type(key_type) :: key
            integer(int32), allocatable :: ikey(:)
            complex :: value
            logical :: found

            complex :: norm_factor

            ! Foreach in gates
            call stv%amplitudes_map%get_all_keys(keys)
            do i = 1, stv%last_gate_placed
                norm_factor = 0
                allocate(after_compute)
                call after_compute%init(hasher=fnv_1a_hasher)
                gate = stv%gates(i)
                !! Possible OMP DO
                !! Parallel with local maps
                do j = 1, size(keys)
                    call stv%amplitudes_map%get_other_data(keys(j), any_value, found)
                    if (.not. found) cycle

                    select type(any_value)
                        type is (complex)
                            value = any_value
                        class default
                    end select
                    if (abs(real(value)) < 1.0e-8 .and. abs(aimag(value)) < 1.0e-8) then
                        cycle 
                    end if

                    call get(keys(j), ikey)
                    ! Maybe this should return a mask list and find a way to do everything with only one operation afterwards ==>
                    ! list comprehension or something alike
                    idxs = get_indices(gate%tgt, ikey(1))

                    s_idxs = size(idxs)
                    allocate(amps(s_idxs))
                    allocate(new_amps(s_idxs))

                    !! Fill up amps for 
                    do k = 1, s_idxs
                        call set(key, (/idxs(k)/))
                        call stv%amplitudes_map%get_other_data(key, any_value, found)
                        if (found) then
                            select type(any_value)
                                type is (complex)
                                    value = any_value
                                class default
                            end select
                            amps(k) = value
                        else
                            amps(k) = cmplx(0, 0)
                        end if
                    end do

                    !! FP32 calc => FP16 storage
                    new_amps = matmul(gate%base_gate%matrix, amps)
                    
                    do k = 1, s_idxs
                        call set(key, (/idxs(k)/))
                        call after_compute%get_other_data(key, any_value, found)
                        !! Mby check at other moment
                        if (abs(real(new_amps(k))) < 1.0e-8 .and. abs(aimag(new_amps(k))) < 1.0e-8) then
                            cycle 
                        end if
                        if (found) then
                            select type(any_value)
                                type is (complex)
                                    value = any_value
                                class default
                            end select
                            call after_compute%set_other_data(key, value + new_amps(k))
                        else 
                            call after_compute%map_entry(key, new_amps(k))
                        end if
                        norm_factor = norm_factor + new_amps(k)
                    end do

                    deallocate(amps)
                    deallocate(new_amps)

                end do
                !Find better way to normalize
                
                call move_alloc(after_compute, stv%amplitudes_map)
                call stv%amplitudes_map%get_all_keys(keys)
                do j = 1, size(keys)
                    call stv%amplitudes_map%get_other_data(keys(j), any_value, found)
                    if (found) then
                        select type(any_value)
                            type is (complex)
                                value = any_value
                            class default
                        end select
                        call stv%amplitudes_map%set_other_data(keys(j), value / norm_factor)
                    end if
                end do
            end do
            
            deallocate(keys)

        end subroutine

        function get_indices(targeted_bits, base_state)
            integer(int32), dimension(:) :: targeted_bits
            integer(int32) :: base_state, bit_idx, i, s, s_pow, current_state, mask
            integer(int32), dimension(:), allocatable :: get_indices
            
            s = size(targeted_bits)
            s_pow = 2 ** s
            allocate(get_indices(s_pow))
            
            do bit_idx = 0, s_pow - 1
                current_state = base_state
                do i = 1, s
                    mask = shiftl(1, targeted_bits(s - i + 1))
                    if (btest(bit_idx, i-1)) then
                        current_state = ior(current_state, mask)
                    else
                        current_state = iand(current_state, not(mask))
                    end if
                end do
                get_indices(bit_idx + 1) = current_state
            end do

        end function

end module m_statevec
