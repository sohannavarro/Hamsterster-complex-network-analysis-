include './subroutines.f90'

program main
        use subroutines
        implicit none
        character(100) :: input_file
        character :: dumb
        integer, allocatable :: edge_list(:,:), D(:), V(:), start_pointer(:), active_nodes(:), active_edges(:,:)
        integer, allocatable :: active_pointers(:)
        integer :: number_lines, skip_lines, skip_lines2, i, j, io, unit_input, N, E, random_integer
        integer :: number_infected_nodes, l, n_simulation, node, number_of_lambdas
        real :: time_final, dt, random, lambda, lambda_initial, lambda_final
        real, allocatable :: rho(:)
        logical, allocatable :: mask_out(:)
        

        !input_file = './subelj_euroroad/out.subelj_euroroad_euroroad'
        !input_file = './example_network.dat'
        !input_file = './clean_network/clean_network.dat'
        input_file = './out.petster-friendships-hamster-uniq'
        open(newunit=unit_input, file = input_file, iostat = io) 
        N = 0
        E = 0

        skip_lines = 1

        do i = 1, skip_lines
                read(unit_input, *, iostat = io)
        end do
        do i = 1, skip_lines
                read(unit_input, *, iostat = io) dumb, E, N
        end do
        
        allocate(D(N))
        allocate(V(2*E))
        allocate(start_pointer(N))

        call generate_vectors_wrong(unit_input, D, V, N, E, start_pointer, skip_lines)
        rewind(unit_input)        
        
        skip_lines2 = 2   
        do i = 1, skip_lines2
                read(unit_input, *, iostat = io)
        end do

        number_lines = 0
        do
                read(unit_input, *, iostat = io)
                if (io/=0) exit
                number_lines = number_lines + 1
        end do
        rewind(unit_input)

        allocate(edge_list(number_lines, 2))
        
        do i = 1, skip_lines2
                read(unit_input, *, iostat = io)
        end do

        do i = 1, number_lines
                read(unit_input, *) (edge_list(i,j), j = 1, 2)
        end do
        close(unit_input)
        
        time_final = 15.0d0
        dt = 1.0d-2
        
        number_infected_nodes = int(N*0.1) ! Set initial infected nodes to a 10%
        allocate(active_nodes(number_infected_nodes)) ! Even though size=N, only N_I first elements will be non-zero
        
        ! Generate random infected nodes
        
        i = 1
        active_nodes = 0
        do while (i .le. number_infected_nodes)
                call random_number(random)
                
                random_integer = int(random*(N-1)) + 1
                if (all(active_nodes .ne. random_integer)) then
                        active_nodes(i) = random_integer
                        i = i + 1
                end if
        end do
 
        call create_active_links(start_pointer, D, V, active_nodes, active_edges)
        
        allocate(mask_out(N))
        mask_out = .false.
        
        do i = 1, size(active_nodes)
                node = active_nodes(i)
                if (node >= 1 .and. node <= N) then
                        mask_out(node) = .true.
                else
                        print *, "Warning: Invalid node index ", node, " (max is ", N, ")"
                end if
        end do

        rho = merge(1.0d0, 0.0d0, mask_out)
        
        !lambda_initial = 0.001d0
        lambda_initial = 0.02d0
        lambda_final = 1.0d0
        number_of_lambdas = 20
        do l = 0, number_of_lambdas-1
    ! Linear interpolation in log space
                lambda = lambda_initial * (lambda_final/lambda_initial)**(real(l, kind=8)/real(number_of_lambdas-1, kind=8))
        !do l = 1, number_of_lambdas
        !        lambda = real(l*(lambda_final - lambda_initial))/real(number_of_lambdas)

                call runge_kutta(time_final, dt, lambda, rho, D, V, start_pointer)
                call SIS_process(time_final, lambda, start_pointer, D, V, active_nodes, active_edges, n_simulation) 
                
        end do        
contains
        subroutine create_active_links(start_pointer, D, V, active_nodes, active_edges)
                implicit none
                integer, intent(in) :: start_pointer(:), D(:), V(:), active_nodes(:)
                integer, intent(inout), allocatable :: active_edges(:,:)
                integer :: i, j, node, node_infected, n, degree, start_ptr, end_ptr
                integer, allocatable :: neighbors(:), nodes_infected(:), nodes_susceptible(:)
                
                allocate(active_edges(1,2))
                active_edges = 0
                n = 0
                !print*, active_nodes
                do i = 1, size(active_nodes)
                        node = active_nodes(i)
                        if (node .eq. 0) cycle
                        !print*, node
                        degree = D(node)

                        start_ptr = start_pointer(node)
                        end_ptr = start_ptr + degree - 1
                        
                        neighbors = V(start_ptr:end_ptr)
                        allocate(nodes_infected(size(neighbors)))
                        
                        do j = 1, size(neighbors)
                                if (all(active_nodes .ne. neighbors(j))) then
                                        nodes_infected(j) = neighbors(j)
                                end if
                        end do
                        
                        nodes_susceptible = pack(nodes_infected, nodes_infected .ne. 0) ! Nodes not infected from an
                                                                                        ! active link
                        deallocate(nodes_infected)

                        do j = 1, size(nodes_susceptible)
                                node_infected = nodes_susceptible(j)
                                if (n .ne. 0) then
                                        call add_active_link(active_edges, node, node_infected)
                                else
                                        active_edges(1, :) = (/node, node_infected/) ! Start active edges array
                                end if
                        end do
                end do
        end subroutine
        subroutine add_active_node(active_nodes, node)
    implicit none
    integer, intent(in) :: node
    integer, intent(inout), allocatable :: active_nodes(:)
    integer, allocatable :: vector_auxiliar(:)
    integer :: n_elements
    logical :: already_exists

    ! Check if node already exists in the list
    already_exists = .FALSE.
    if (allocated(active_nodes)) then
        do i = 1, size(active_nodes)
            if (active_nodes(i) == node) then
                already_exists = .TRUE.
                exit
            end if
        end do
    end if

    ! Add node if it doesn't exist
    if (.not. already_exists) then
        if (allocated(active_nodes)) then
            n_elements = size(active_nodes)
        else
            n_elements = 0
        end if

        ! Create new array with space for one more element
        allocate(vector_auxiliar(n_elements + 1))

        ! Copy existing elements
        if (n_elements > 0) then
            vector_auxiliar(1:n_elements) = active_nodes
        end if

        ! Add new node at the end
        vector_auxiliar(n_elements + 1) = node

        ! Replace old array with new one
        call move_alloc(vector_auxiliar, active_nodes)
    end if
end subroutine add_active_node
        
        subroutine add_active_link(active_edges, node, node_infected)
                integer, intent(in) :: node, node_infected
                integer, intent(inout), allocatable :: active_edges(:,:)
                integer, allocatable :: vector_auxiliar(:,:)
                integer :: n_rows, n_cols
                logical :: already_exists
                
                already_exists = .FALSE.
                if (allocated(active_edges)) then
                        do i = 1, size(active_edges, 1)
                                if (all(active_edges(i, :) == [node, node_infected])) then
                                        already_exists = .TRUE.
                                        exit
                                end if
                        end do
                end if

                if (.not. already_exists) then
                        if (allocated(active_edges)) then
                                n_rows = size(active_edges, 1)
                                n_cols = size(active_edges, 2)
                        else
                                n_rows = 0
                                n_cols = 2  ! Assuming 2 columns (node, node_infected)
                        end if

                        allocate(vector_auxiliar(n_rows + 1, n_cols))
        
                        if (n_rows > 0) then
                                vector_auxiliar(1:n_rows, :) = active_edges
                        end if
        
                        vector_auxiliar(n_rows + 1, :) = [node, node_infected]
        
                        call move_alloc(vector_auxiliar, active_edges)
                end if
        end subroutine

subroutine remove_element_1d(vec, val, switch_case)
    implicit none
    integer, dimension(:), allocatable, intent(inout) :: vec
    integer, dimension(..), intent(in)               :: val
    character(*), intent(in)                        :: switch_case
    integer, dimension(:), allocatable              :: vec_aux
    logical, dimension(:), allocatable              :: mask
    integer                                        :: i

    select rank(val)
    rank(0)  ! Scalar value
        select case(switch_case)
        case('index')
            if (val < 1 .or. val > size(vec)) return
            vec_aux = [vec(1:val-1), vec(val+1:)]
        case('value')
            mask = (vec /= val)
            vec_aux = pack(vec, mask)
        case default
            error stop "Invalid switch_case in remove_element_1d"
        end select
    
    rank(1)  ! Array value
        select case(switch_case)
        case('index')
            ! Remove multiple indices (sorted in descending order)
            do i = size(val), 1, -1
                if (val(i) >= 1 .and. val(i) <= size(vec)) then
                    vec = [vec(1:val(i)-1), vec(val(i)+1:)]
                end if
            end do
            return
        case('value')
            mask = .true.
            do i = 1, size(vec)
                if (any(vec(i) == val)) mask(i) = .false.
            end do
            vec_aux = pack(vec, mask)
        case default
            error stop "Invalid switch_case in remove_element_1d"
        end select
    end select
    
    call move_alloc(vec_aux, vec)
end subroutine remove_element_1d

subroutine remove_element_2d(vec, val, switch_case)
    implicit none
    integer, dimension(:,:), allocatable, intent(inout) :: vec
    integer, dimension(..), intent(in)                 :: val
    character(*), intent(in)                          :: switch_case
    integer, dimension(:,:), allocatable              :: vec_aux
    logical, dimension(:), allocatable                :: mask
    integer                                          :: i, j, k, nrows, ncols

    nrows = size(vec, 1)
    ncols = size(vec, 2)

    select rank(val)
    rank(0)  ! Scalar value
        select case(switch_case)
        case('index')
            if (val < 1 .or. val > nrows) return
            allocate(vec_aux(nrows-1, ncols))
            if (val > 1) vec_aux(1:val-1,:) = vec(1:val-1,:)
            if (val < nrows) vec_aux(val:,:) = vec(val+1:,:)
        case('value')
            allocate(mask(nrows))
            do i = 1, nrows
                mask(i) = all(vec(i,:) /= val)
            end do
            allocate(vec_aux(count(mask), ncols))
            k = 0
            do i = 1, nrows
                if (mask(i)) then
                    k = k + 1
                    vec_aux(k,:) = vec(i,:)
                end if
            end do
        case default
            error stop "Invalid switch_case in remove_element_2d"
        end select
    
    rank(1)  ! Array value
        select case(switch_case)
        case('index')
            ! Remove multiple rows
            allocate(mask(nrows))
            mask = .true.
            do i = 1, size(val)
                if (val(i) >= 1 .and. val(i) <= nrows) then
                    mask(val(i)) = .false.
                end if
            end do
            allocate(vec_aux(count(mask), ncols))
            k = 0
            do i = 1, nrows
                if (mask(i)) then
                    k = k + 1
                    vec_aux(k,:) = vec(i,:)
                end if
            end do
        case('value')
            allocate(mask(nrows))
            mask = .true.
            do i = 1, nrows
                do j = 1, size(val)
                    if (any(vec(i,:) == val(j))) then
                        mask(i) = .false.
                        exit
                    end if
                end do
            end do
            allocate(vec_aux(count(mask), ncols))
            k = 0
            do i = 1, nrows
                if (mask(i)) then
                    k = k + 1
                    vec_aux(k,:) = vec(i,:)
                end if
            end do
        case default
            error stop "Invalid switch_case in remove_element_2d"
        end select
    end select
    
    call move_alloc(vec_aux, vec)
end subroutine remove_element_2d
subroutine runge_kutta(time_final, dt, lambda, rho, D, V, start_pointer)
                implicit none
                real, intent(in) :: time_final, dt, lambda, rho(:)
                integer, intent(in) :: D(:), V(:), start_pointer(:)
                character(100) :: output_file, char_lambda
                integer :: unit_out, iteration
                real :: t, k1(size(rho)), k2(size(rho)), k3(size(rho)), k4(size(rho))
                real :: rho1(size(rho)), rho2(size(rho)), rho3(size(rho)), rho4(size(rho)) 
                real :: rho_n(size(rho)), aux(size(rho))
                
                write(char_lambda, '(F8.6)') lambda 
                output_file = './results_dynamics/rk/runge_kutta_l' // trim(adjustl(char_lambda)) // '.out'
                open(newunit = unit_out, file = output_file)
                
                rho1 = rho
                t = 0.d0
                iteration = 0
                do while (t .lt. time_final .or. iteration .lt. 100000)
                        call rk_function(lambda, rho1, D, V, start_pointer, k1)
                        rho2 = rho1 + 0.5d0*dt*k1

                        call rk_function(lambda, rho2, D, V, start_pointer, k2)
                        rho3 = rho1 + 0.5d0*dt*k2

                        call rk_function(lambda, rho3, D, V, start_pointer, k3)
                        rho4 = rho1 + dt*k3

                        call rk_function(lambda, rho4, D, V, start_pointer, k4)

                        rho_n = rho1 + dt/6.0d0 * (k1 + 2.0d0*k2 + 2.0d0*k3 + k4)
                        rho1 = rho_n

                        write(unit_out, *) t, sum(rho1)/(dble(size(rho1)))
                        !aux = rho_n
                        !rho_n = rho1
                        iteration = iteration + 1
                        t = t + dt
                end do
                close(unit_out)
        end subroutine
        
        subroutine rk_function(lambda, rho, D, V, start_pointer, rho_out)
                implicit none
                real, intent(in) :: lambda, rho(:)
                integer, intent(in) :: D(:), V(:), start_pointer(:)
                real, intent(out) :: rho_out(:)
                real :: sum, one_minus_rho
                integer :: i, j, start_ptr, end_ptr

                do i = 1, size(rho)
                        sum = 0.0d0
                        start_ptr = start_pointer(i)
                        end_ptr = start_ptr + D(i) - 1
                        
                        do j = start_ptr, end_ptr
                                sum = sum + rho(V(j))
                        end do

                        one_minus_rho = (1.0d0 - rho(i))                        
                        rho_out(i) = -rho(i) + lambda*sum*one_minus_rho
                end do
        end subroutine

        subroutine SIS_process(time_final, lambda, start_pointer, D, V, active_nodes, active_edges, n_simulation)
                implicit none
                integer, intent(in) :: D(:), V(:), start_pointer(:), n_simulation
                integer, intent(inout) :: active_nodes(:), active_edges(:,:)
                real, intent(in) :: time_final, lambda
                integer :: active_pointers(size(V)), active_pointers_rest(size(V)) 
                integer, allocatable :: active_nodes_aux(:), active_edges_aux(:, :)
                integer :: i, j, k, node, node1, node2, other_node, degree, start_ptr, end_ptr, pos, idx
                integer :: iteration, unit_out_sim, num_active_edges, num_infected_nodes, n(size(start_pointer))
                integer, allocatable :: neighbors(:)
                real :: t, rand, probability_recovery, rand2, rho, inverse_lambda
                character(100) :: output_sim_file, char_lambda
                logical :: mask_out(size(start_pointer))
                
                active_pointers = 0
                t = 0.0d0
                
                allocate(active_nodes_aux(size(active_nodes)))
                allocate(active_edges_aux(size(active_edges, 1), size(active_edges, 2)))

                active_nodes_aux = active_nodes
                active_edges_aux = active_edges

                ! Create array of pointers for active edges
                do i = 1, size(active_nodes_aux)
                        node = active_nodes_aux(i)
                        if (node .eq. 0) cycle ! Not real active node
                        degree = D(node)
                        start_ptr = start_pointer(node)
                        end_ptr = start_ptr + degree - 1
                        neighbors = V(start_ptr:end_ptr)

                        do j = 1, size(active_edges_aux, 1)
                                if (any(active_edges_aux(j,:) .eq. node)) then
                                        node1 = active_edges_aux(j, 1)
                                        node2 = active_edges_aux(j, 2)
                                        
                                        ! Find the neighbor (other node in the link)
                                        if (node1 .eq. node) then
                                                other_node = node2
                                        else
                                                other_node = node1
                                        end if
                                        
                                        pos = findloc(neighbors, other_node, dim=1)
                                        
                                        !active_pointers(pos + start_ptr - 1) = j
                                        ! Only proceed if neighbor was found
                                        if (pos > 0) then
                                                ! Calculate index with bounds checking
                                                idx = pos + start_pointer(node) - 1
                                                if (idx > 0 .and. idx <= size(active_pointers)) then
                                                        active_pointers(idx) = j
                                                else
                                                ! Handle error: index out of bounds
                                                        print *, "Warning: Calculated index out of bounds"
                                                end if
                                        else
                                                ! Handle case where neighbor not found
                                                print *, "Warning: Neighbor not found for node ", active_nodes_aux(i)
                                        end if
                                end if
                        end do
                end do
                
                write(char_lambda, '(F8.6)') lambda        
                output_sim_file = './results_dynamics/simulation_l' // trim(adjustl(char_lambda)) // '.out'
                open(newunit = unit_out_sim, file = output_sim_file)
                !write(unit_out_sim, *) 't       rho'
                     
                iteration = 0                 
                        
                do while (t .lt. time_final .or. iteration .lt. 100000)
                        num_active_edges = size(active_edges_aux, 1)
                        num_infected_nodes = size(active_nodes_aux)

                        call update_time(t, lambda, num_infected_nodes, num_active_edges)
                               
                        inverse_lambda = 1.0d0/real(num_infected_nodes + lambda*num_active_edges)
 
                        probability_recovery = real(num_infected_nodes)*inverse_lambda
                                
                        call random_number(rand)

                        ! Node recovers
                        if (rand .lt. probability_recovery) then
                                call recovery(active_nodes_aux, active_edges_aux, active_pointers, &
                                        D, V, start_pointer)
                        else
                                call infection(active_nodes_aux, active_edges_aux, active_pointers, &
                                        D, V, start_pointer)
                        end if
                        mask_out = .false.
                        mask_out(active_nodes_aux) = .true.
                        !where (active_nodes_aux .ne. 0) mask_out = .true.
                        
                        n = mask_out
                        rho = real(sum(n))/real(size(n))

                        write(unit_out_sim, *) t, rho
                                
                        if (rho .lt. 1d-14) exit
                                
                        iteration = iteration + 1
                end do                      
        end subroutine
        
        subroutine update_time(t, lambda, num_infected_nodes, num_active_edges)
                implicit none
                integer, intent(in) :: num_active_edges, num_infected_nodes
                real, intent(in) :: lambda
                real, intent(inout) :: t
                real :: random, lambda1, exponential_term
                
                call random_number(random)
                lambda1 = num_infected_nodes + lambda*num_active_edges
                exponential_term = -1.0d0/lambda1*dlog(1.0d0 - mod(random, 1.0d0))
                t = t + exponential_term
        end subroutine  
        
        subroutine recovery(active_nodes_aux, active_edges_aux, active_pointers, D, V, start_pointer)
                implicit none
                integer, intent(in) :: D(:), V(:), start_pointer(:)
                integer, intent(inout) :: active_pointers(:)
                integer, allocatable, intent(inout) :: active_nodes_aux(:), active_edges_aux(:,:)
                real :: random
                integer :: idx, i, node, degree, start_ptr, end_ptr, active_pointers_rest(size(V))
                integer :: node1, degree1, start_ptr1, end_ptr1, location
                integer, allocatable :: position_removed_edges(:), nodes_to_add(:)
                
                ! Choose random node making sure it is not 0 (not real active node)
                node = 0
                do while (node .eq. 0)
                        call random_number(random)
                        idx = int(random*dble(size(active_nodes_aux) - 1)) + 1
                        node = active_nodes_aux(idx)
                end do
                        
                degree = D(node)
                
                call remove_element_1d(active_nodes_aux, node, 'value')
                
                ! Locate old active links (the ones that are removed when removing that node)             
                start_ptr = start_pointer(node)
                end_ptr = start_ptr + degree - 1
                
                !print*, 'Node: ', node
                !print*, 'Degree: ', degree
                !print*, 'Start pointer: ', start_ptr
                !print*, 'End pointer: ', end_ptr

                position_removed_edges = pack(active_pointers(start_ptr:end_ptr), active_pointers(start_ptr:end_ptr) .ne. 0)
                ! Find new links that will be formed 
                nodes_to_add = pack(V(start_ptr:end_ptr), V(start_ptr:end_ptr) .ne. 0)

                ! Remove old active links
                call remove_element_2d(active_edges_aux, position_removed_edges, 'index')

                ! Remove pointers to those old active links
                active_pointers(start_ptr:end_ptr) = 0
                active_pointers_rest = 0
                
                do i = 1, size(position_removed_edges)
                        where (active_pointers .gt. position_removed_edges(i)) &
                                        active_pointers_rest = active_pointers_rest - 1   
                end do

                active_pointers = active_pointers + active_pointers_rest

                ! Append new active links
                do i = 1, size(nodes_to_add)
                        node1 = nodes_to_add(i)
                        call add_active_link(active_edges_aux, node, node1)
                        
                        degree1 = D(node1)
                        start_ptr1 = start_pointer(node1)
                        end_ptr1 = start_ptr1 + degree1 - 1
                        location = findloc(V(start_ptr1:end_ptr1), node, dim = 1)
                        active_pointers(start_ptr1 + location - 1) = size(active_edges_aux, 1)
                end do

        end subroutine
        subroutine infection(active_nodes_aux, active_edges_aux, active_pointers, D, V, start_pointer)
                implicit none
                integer, intent(inout) :: active_pointers(:)
                integer, allocatable, intent(inout) :: active_nodes_aux(:), active_edges_aux(:,:)
                integer, intent(in) :: D(:), V(:), start_pointer(:) 
                real :: random
                integer :: i, idx, node1, node2, start_ptr, end_ptr, active_pointers_rest(size(V))
                integer, allocatable :: broken_neighbors(:), neighbors(:)
                logical :: mask(size(V))

                call random_number(random)
                idx = int(random*real(size(active_edges_aux, 1) - 1)) + 1
                
                ! Choose link that will generate the infection (infected node passes infection to susceptible node)
                node1 = active_edges_aux(idx, 1)
                node2 = active_edges_aux(idx, 2)
                if (any(active_nodes_aux .eq. node1)) then
                        node1 = node2              
                end if
                
                ! Break active links due to the infection
                mask = .false.
                where (V .eq. node1) mask = .true.
                broken_neighbors = pack(active_pointers, mask .and. active_pointers .ne. 0)
                
                call remove_element_2d(active_edges_aux, broken_neighbors, 'index')
                where (mask) active_pointers = 0
                active_pointers_rest = 0
                
                do i = 1, size(broken_neighbors)
                        where (active_pointers .gt. broken_neighbors(i)) active_pointers_rest = active_pointers_rest - 1
                end do
                active_pointers = active_pointers + active_pointers_rest

                ! Append infected node
                call add_active_node(active_nodes_aux, node1)
                
                ! Append new active links
                start_ptr = start_pointer(node1)
                end_ptr = start_ptr + D(node1) - 1

                allocate(neighbors(size(V(start_ptr:end_ptr))))
                neighbors = V(start_ptr:end_ptr)

                do i = 1, size(neighbors)               
                        if (all(active_nodes_aux .ne. neighbors(i))) then
                                call add_active_link(active_edges_aux, node1, neighbors(i))
                                active_pointers(start_ptr + i - 1) = size(active_edges_aux, 1)
                        end if
                end do                   
                deallocate(neighbors)     
        end subroutine
end program
