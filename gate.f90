module m_gate
    use stdlib_strings, only: to_string
    implicit none

    private :: init_1q_gates, init_2q_gates

    type :: t_base_gate
        character(len=10) :: name
        complex, dimension(:, :), allocatable :: matrix
    end type

    type :: t_gate
        integer, dimension(:), allocatable :: tgt
        type(t_base_gate) :: base_gate
    end type 

    type(t_base_gate) :: X, Y, Z, H, S, CNOT, CZ, SWAP

    contains
        pure function make_gate(name, mat) result(g)
            character(len=*), intent(in) :: name
            complex, intent(in) :: mat(:,:)
            type(t_base_gate) :: g

            g%name = name
            allocate(g%matrix(size(mat,1), size(mat,2)))
            g%matrix = mat
        end function make_gate

        function make_rz_gate(theta) result(g)
            real, intent(in) :: theta
            type(t_base_gate) :: g
            real :: c, s

            c = cos(theta / 2.0)
            s = sin(theta / 2.0)

            g = make_gate("RZ(" // to_string(theta) // ")", &
                reshape([cmplx(c, 0), cmplx(0, -s), &
                cmplx(0, -s), cmplx(0, c)], [2, 2]))
        end function make_rz_gate

        subroutine init_gates()
            call init_1q_gates()
            call init_2q_gates()
        end subroutine

        subroutine init_1q_gates()
            real, parameter :: inv_sqrt2 = 1.0 / sqrt(2.0)
            X = make_gate("X", &
                reshape([cmplx(0, 0), cmplx(1, 0), &
                cmplx(1, 0), cmplx(0, 0)], [2, 2]))

            Y = make_gate("Y", &
                reshape([cmplx(0, 0), cmplx(0, -1), &
                cmplx(0, 1), cmplx(0, 0)], [2, 2]))

            Z = make_gate("Z", &
                reshape([cmplx(1,0), cmplx(0,0), &
                cmplx(0,0), cmplx(-1,0) ], [2,2]))

            H = make_gate("H", &
                reshape([cmplx(inv_sqrt2, 0), cmplx(inv_sqrt2, 0), &
                cmplx(inv_sqrt2, 0), cmplx(-inv_sqrt2, 0)], [2,2]))

            S = make_gate("S", &
                reshape([cmplx(1,0), cmplx(0,0), &
                cmplx(0,0), cmplx(0,1) ], [2,2]))
        end subroutine

        subroutine init_2q_gates()
            CNOT = make_gate("CNOT", &
                reshape([cmplx(1, 0), cmplx(0, 0), cmplx(0, 0), cmplx(0, 0), &
                cmplx(0, 0), cmplx(1, 0), cmplx(0, 0), cmplx(0, 0), &
                cmplx(0, 0), cmplx(0, 0), cmplx(0, 0), cmplx(1, 0), &
                cmplx(0, 0), cmplx(0, 0), cmplx(1, 0), cmplx(0, 0)], &
                [4, 4]))

            CZ = make_gate("CZ", &
                reshape([cmplx(1,0), cmplx(0,0), cmplx(0,0), cmplx(0,0), &
                cmplx(0,0), cmplx(1,0), cmplx(0,0), cmplx(0,0), &
                cmplx(0,0), cmplx(0,0), cmplx(1,0), cmplx(0,0), &
                cmplx(0,0), cmplx(0,0), cmplx(0,0), cmplx(-1,0)], [4,4]))

            SWAP = make_gate("SWAP", &
                reshape([cmplx(1,0), cmplx(0,0), cmplx(0,0), cmplx(0,0), &
                cmplx(0,0), cmplx(0,0), cmplx(1,0), cmplx(0,0), &
                cmplx(0,0), cmplx(1,0), cmplx(0,0), cmplx(0,0), &
                cmplx(0,0), cmplx(0,0), cmplx(0,0), cmplx(1,0)], [4,4]))
        end subroutine
        

end module m_gate
