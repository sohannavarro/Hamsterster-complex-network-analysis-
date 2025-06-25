subroutine generate_neighbors_lattice(N, D, V, start_pointer)
        implicit none
        integer, intent(in) :: N, D(:)
        integer, intent(inout) :: V(:), start_pointer(:)
        integer :: i, k, current_pointer(N), neighbor, degree

        degree = D(1)
        start_pointer(1) = 1

        do i = 2, N
                start_pointer(i) = start_pointer(i-1) + degree
        end do

        current_pointer = start_pointer

        do i = 1, N
                do k = 1, degree/2
                        neighbor = mod(i + k - 1, N) + 1
                        V(current_pointer(i)) = neighbor
                        current_pointer(i) = current_pointer(i) + 1

                        neighbor = mod(i - k - 1 + N, N) + 1
                        V(current_pointer(i)) = neighbor
                        current_pointer(i) = current_pointer(i) + 1
                end do

                if (mod(degree, 2) == 1) then
                        neighbor = mod(i + degree/2, N) + 1
                        V(current_pointer(i)) = neighbor
                        current_pointer(i) = current_pointer(i) + 1
                end if
        end do
end subroutine

subroutine obtain_clustering_coefficient(N, D, V, start_pointer, global_cc)
                implicit none
                integer, intent(in) :: D(:), V(:), start_pointer(:), N
                real, intent(out) :: global_cc
                integer :: i, triangles_total, triplets_total
                integer :: ptr, end_ptr, j, k, neighbor1, neighbor2

                triangles_total = 0
                triplets_total = 0

                do i = 1, N
                        if (D(i) < 2) cycle  
                        ptr = start_pointer(i)
                        end_ptr = ptr + D(i) - 1

                        triplets_total = triplets_total + (D(i) * (D(i) - 1)) / 2

                        do j = ptr, end_ptr - 1
                                neighbor1 = V(j)

                                do k = j + 1, end_ptr
                                        neighbor2 = V(k)

                                        if (is_connected(neighbor1, neighbor2, D, V, start_pointer)) then
                                                triangles_total = triangles_total + 1
                                        end if

                                end do
                        end do
                end do
                global_cc = real(triangles_total) / real(triplets_total)

        end subroutine

        logical function is_connected(u, b, D, V, start_ptr)
        integer, intent(in) :: u, b, D(:), V(:), start_ptr(:)
        integer :: ptr, end_ptr

        is_connected = .false.
        ptr = start_ptr(u)
        end_ptr = ptr + D(u) - 1

        do while (ptr <= end_ptr)
            if (V(ptr) == b) then
                is_connected = .true.
                exit
            end if
            ptr = ptr + 1
        end do
        end function
subroutine rewiring(N, D, V, start_pointer, average_degree, beta, D_modified, V_modified, start_pointer_modified)
    implicit none
    integer, intent(in) :: N, D(:), V(:), start_pointer(:)
    real, intent(in) :: beta, average_degree
    integer, intent(inout) :: D_modified(:), V_modified(:), start_pointer_modified(:)
    integer :: i, n_modified_edges, rand1, rand2, pointer1, pointer2, neighbor1, neighbor2
    real :: random1, random2, random3, random4

    n_modified_edges = int(beta * N * average_degree / 2)  ! Adjusted for clarity
    
    start_pointer_modified = start_pointer
    V_modified = V
    D_modified = D

    do i = 1, n_modified_edges
        ! Select two random nodes
        call random_number(random1)
        call random_number(random2)
        rand1 = 1 + floor(N * random1)
        rand2 = 1 + floor(N * random2)

        ! Skip if same node or no edges
        if (rand1 == rand2 .or. D_modified(rand1) < 1 .or. D_modified(rand2) < 1) cycle

        ! Select random neighbors of rand1 and rand2
        call random_number(random3)
        call random_number(random4)
        pointer1 = start_pointer_modified(rand1) + floor(D_modified(rand1) * random3)
        pointer2 = start_pointer_modified(rand2) + floor(D_modified(rand2) * random4)

        neighbor1 = V_modified(pointer1)
        neighbor2 = V_modified(pointer2)

        ! Skip if rewiring would create a self-loop or duplicate edge
        if (neighbor1 == rand2 .or. neighbor2 == rand1) cycle
        if (is_connected(rand1, neighbor2, D_modified, V_modified, start_pointer_modified)) cycle
        if (is_connected(rand2, neighbor1, D_modified, V_modified, start_pointer_modified)) cycle

        ! Rewire the edges
        V_modified(pointer1) = neighbor2
        V_modified(pointer2) = neighbor1
    end do
end subroutine
        !subroutine rewiring(N, D, V, start_pointer, average_degree, beta, D_modified, V_modified, start_pointer_modified)
!        implicit none
!        integer, intent(in) :: N, D(:), V(:), start_pointer(:), average_degree
!        real, intent(in) :: beta
!        integer, intent(inout) :: D_modified(:), V_modified(:), start_pointer_modified(:)
!        integer :: i, n_modified_edges, rand1, rand2, pointer1, pointer2, neighbor1, neighbor2
!        real :: random1, random2
!
!        n_modified_edges = int(3*beta*N*average_degree/2)
!        
!        print*, 'Modified edges: ', n_modified_edges
!        print*, 'Betaaaaa: ', beta
!
!        start_pointer_modified = start_pointer
!        V_modified = V
!        D_modified = D
!
!        do i = 1, n_modified_edges
!                call random_number(random1)
!                call random_number(random2)
!
!                rand1 = 1 + floor(N*random1)
!                rand2 = 1 + floor(N*random2)
!
!                !print*, rand1, rand2
!
!                pointer1 = start_pointer_modified(rand1)
!                pointer2 = start_pointer_modified(rand2)
!
!                neighbor1 = V_modified(pointer1)
!                neighbor2 = V_modified(pointer2)
!
!                if (neighbor1 == neighbor2) cycle
!                if (is_connected(neighbor1, neighbor2, D_modified, V_modified, start_pointer_modified)) cycle
!
!                V_modified(pointer1) = neighbor2
!                V_modified(pointer2) = neighbor1
!        end do
!end subroutine
subroutine obtain_aspl(N, D, V, start_pointer, avg_path_length)
                implicit none
                integer, intent(in) :: N, D(:), V(:), start_pointer(:)
                real, intent(out) :: avg_path_length

                integer :: i, j, total_pairs, path_lengths(N), current_node
    integer :: queue(N), visited(N), front, rear
    real :: sum_paths

    sum_paths = 0.0
    total_pairs = 0

    do i = 1, N
        visited = 0
        path_lengths = -1  
        front = 1
        rear = 1
        queue(front) = i
        visited(i) = 1
        path_lengths(i) = 0

        do while (front <= rear)
            current_node = queue(front)
            front = front + 1

            do j = start_pointer(current_node), start_pointer(current_node) + D(current_node) - 1
                if (visited(V(j)) == 0) then
                    rear = rear + 1
                    queue(rear) = V(j)
                    visited(V(j)) = 1
                    path_lengths(V(j)) = path_lengths(current_node) + 1
                end if
            end do
        end do


        do j = 1, N
            if (j /= i .and. path_lengths(j) > 0) then
                sum_paths = sum_paths + path_lengths(j)
                total_pairs = total_pairs + 1
            end if
        end do
    end do

    if (total_pairs > 0) then
        avg_path_length = sum_paths / real(total_pairs)
    else
        avg_path_length = -1.0 
    end if

        end subroutine


