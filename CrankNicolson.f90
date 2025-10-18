program crank_nicolson_fortran
    implicit none
    
    ! --- Variables para argumentos de línea de comandos ---
    integer :: n_args, status, id_escenario
    character(len=20) :: arg_str
    
    ! --- Parámetros de simulación ---
    real(8) :: alpha, k, t_max
    integer :: m
    
    ! --- Variables locales ---
    real(8), parameter :: l = 1.0d0
    real(8) :: h
    integer :: m_pts, n_steps, i, j, k_loop
    real(8) :: lambda_cn
    
    ! Variables para la construcción de matrices
    real(8) :: diag_a, off_diag_a, diag_b, off_diag_b
    real(8) :: x_i

    ! Variables para la simulación
    real(8), dimension(:), allocatable :: u_interior
    ! a_matrix es la matriz A CONSTANTE
    real(8), dimension(:,:), allocatable :: a_matrix, b_matrix 
    ! a_temp es la matriz temporal usada por DGESV
    real(8), dimension(:,:), allocatable :: a_temp 
    
    real(8) :: total_error, current_error
    real(8) :: t_final, u_exact_val
    
    ! Variables para medir tiempo
    integer :: count_start, count_end, count_rate
    real(8) :: time_total

    ! Variables para LAPACK (DGESV)
    integer, dimension(:), allocatable :: ipiv
    real(8), dimension(:), allocatable :: b_vector 
    integer :: info
    
    ! Constante PI
    real(8) :: pi
    pi = acos(-1.0d0)

    ! -------------------------------------
    ! 1. Lectura de argumentos de línea de comandos
    ! -------------------------------------
    n_args = command_argument_count()
    if (n_args < 5) then 
        write(*,*) 'Uso: ./cn_fortran <alpha> <m> <k> <t_max> <id_escenario>'
        stop
    end if
    
    call get_command_argument(1, arg_str, status=status)
    read(arg_str, *) alpha
    
    call get_command_argument(2, arg_str, status=status)
    read(arg_str, *) m
    
    call get_command_argument(3, arg_str, status=status)
    read(arg_str, *) k
    
    call get_command_argument(4, arg_str, status=status)
    read(arg_str, *) t_max

    call get_command_argument(5, arg_str, status=status)
    read(arg_str, *) id_escenario 

    ! -------------------------------------
    ! 2. Inicialización
    ! -------------------------------------
    call system_clock(count_start, count_rate) ! ⏱️ INICIO
    
    m_pts = m - 1
    h = l / m
    n_steps = int(floor(t_max / k))
    
    ! Asignar memoria
    allocate(u_interior(m_pts), ipiv(m_pts), b_vector(m_pts))
    allocate(a_matrix(m_pts, m_pts), b_matrix(m_pts, m_pts))
    allocate(a_temp(m_pts, m_pts)) ! <--- CORRECCIÓN 1: Matriz temporal para DGESV

    ! Cálculo de lambda
    lambda_cn = alpha * k / (h**2)

    ! Construcción de A y B (A_matrix es constante y NO se debe modificar)
    diag_a = 1.0d0 + lambda_cn
    off_diag_a = -lambda_cn / 2.0d0
    diag_b = 1.0d0 - lambda_cn
    off_diag_b = lambda_cn / 2.0d0

    a_matrix = 0.0d0
    b_matrix = 0.0d0

    do i = 1, m_pts
        x_i = h * i
        a_matrix(i, i) = diag_a
        b_matrix(i, i) = diag_b
        if (i > 1) then
            a_matrix(i, i - 1) = off_diag_a
            b_matrix(i, i - 1) = off_diag_b
        end if
        if (i < m_pts) then
            a_matrix(i, i + 1) = off_diag_a
            b_matrix(i, i + 1) = off_diag_b
        end if
        u_interior(i) = sin(pi * x_i)
    end do

    ! -------------------------------------
    ! 3. Evolución Temporal y Cálculo de Error
    ! -------------------------------------
    total_error = 0.0d0
    
    do j = 1, n_steps 
        
        ! a) Cálculo del lado derecho b = B * U
        b_vector = matmul(b_matrix, u_interior)
        
        ! b) Resolver A * U_next = b (LAPACK DGESV)
        ! Copia A a la matriz temporal, ya que DGESV la destruye.
        a_temp = a_matrix ! <--- CORRECCIÓN 1: Copia A
        
        call dgesv(m_pts, 1, a_temp, m_pts, ipiv, b_vector, m_pts, info) ! <--- Usar a_temp
        
        if (info /= 0) then
            write(*,*) 'Error en DGESV, info = ', info
            exit
        end if
        
        u_interior = b_vector
        
        ! c) Calcular error solo en el último paso
        if (j == n_steps) then
            t_final = real(j, kind=8) * k
            current_error = 0.0d0
            do i = 1, m_pts
                u_exact_val = exp(-(pi**2) * alpha * t_final) * sin(pi * (h*i))
                current_error = current_error + abs(u_interior(i) - u_exact_val)
            end do
            total_error = current_error / (m_pts + 2)
        end if
    end do
    
    call system_clock(count_end, count_rate) ! ⏱️ FIN
    time_total = real(count_end - count_start, kind=8) / real(count_rate, kind=8)

    ! -------------------------------------
    ! 4. Escritura a CSV
    ! -------------------------------------
    open(unit=10, file='resultados_rendimiento.csv', access='append', action='write', position='append', status='old')
    
    ! Formato corregido (E12.6 en lugar de E10.4 para el error)
    write(10, '(I0, A, I0, A, F8.6, A, F8.6, A, I0, A, E12.6, A, F10.6)') &
     id_escenario, ',Fortran (LAPACK/BLAS),', m, ',', h, ',', k, ',', n_steps, ',', total_error, ',', time_total

    close(unit=10)

    ! Liberar memoria
    deallocate(u_interior, ipiv, b_vector, a_matrix, b_matrix, a_temp) ! <--- Liberar a_temp

end program crank_nicolson_fortran