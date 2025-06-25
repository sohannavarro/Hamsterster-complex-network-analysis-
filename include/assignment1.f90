subroutine generate_vectors(unit, D, V, N, E, start_pointer, skip_lines)
    implicit none
    integer, intent(inout) :: D(:), V(:), start_pointer(:)
    integer, intent(in) :: unit, N, E, skip_lines
    integer :: i, j, index1, index2, io, current_pointer(N)
    
    ! Initialize degree counts to zero
    D = 0
    
    ! First pass: count degrees
    do i = 1, skip_lines
        read(unit, *, iostat = io)
    end do
    
    do i = 1, E
        read(unit, *, iostat = io) index1, index2
        if (io /= 0) exit
        D(index1) = D(index1) + 1
        D(index2) = D(index2) + 1
    end do
    
    ! Calculate start pointers
    start_pointer(1) = 1
    do i = 2, N
        start_pointer(i) = start_pointer(i-1) + D(i-1)
    end do
    
    ! Initialize V to zero (temporary)
    V = 0
    
    ! Second pass: build adjacency list
    rewind(unit)
    do i = 1, skip_lines
        read(unit, *, iostat = io)
    end do
    
    current_pointer = start_pointer
    
    do i = 1, E
        read(unit, *, iostat = io) index1, index2
        if (io /= 0) exit
        
        ! Add neighbors (checking for valid indices)
        if (current_pointer(index1) <= size(V)) then
            V(current_pointer(index1)) = index2
            !print*, 'V(',current_pointer(index1),') = ', index2
            current_pointer(index1) = current_pointer(index1) + 1
        end if
        
        if (current_pointer(index2) <= size(V)) then
            V(current_pointer(index2)) = index1
            !print*, 'V(',current_pointer(index2),') = ', index1
            current_pointer(index2) = current_pointer(index2) + 1
        end if
    end do
    
    ! Verify no zeros remain (except possibly for degree-0 nodes)
    do i = 1, N
        if (D(i) > 0) then
            do j = start_pointer(i), start_pointer(i) + D(i) - 1
                if (V(j) == 0) then
                    print *, "Warning: Zero found in adjacency list for node ", i
                end if
            end do
        end if
    end do
end subroutine
subroutine generate_vectors_wrong(unit, D, V, N, E, start_pointer, skip_lines)
                implicit none
                integer, allocatable, intent(inout) :: D(:), V(:), start_pointer(:)
                integer, intent(in) :: unit, N, E, skip_lines
                integer :: i, index1, index2, io, current_pointer(N)
                
                D = 0
                do i = 1, 2*skip_lines
                        read(unit, *, iostat = io)
                end do

                do
                        read(unit, *, iostat = io) index1, index2 
                        if (io/=0) then
                                exit
                        end if
                        D(index1) = D(index1) + 1
                        D(index2) = D(index2) + 1
                        !print*, 'D(', index1,') = ', D(index1)
                        !print*, 'D(', index2,') = ', D(index2)
                end do
                
                start_pointer(1) = 1
                
                do i = 2, N
                        start_pointer(i) = start_pointer(i-1) + D(i-1)
                end do

                current_pointer = start_pointer
                
                rewind(unit)
                
                do i = 1, 2*skip_lines
                        read(unit, *, iostat = io)
                end do
                
                do i = 1, E
                        read(unit, *, iostat = io) index1, index2
                        if (io/=0) then
                                exit
                        end if
                        
                        V(current_pointer(index1)) = index2
                        current_pointer(index1) = current_pointer(index1) + 1
                        
                        V(current_pointer(index2)) = index1
                        current_pointer(index2) = current_pointer(index2) + 1
                end do
        end subroutine
        
        subroutine obtain_degree_distributions(D, N, degree_distribution, ccdf)
                implicit none
                integer, intent(in) :: D(:), N
                integer, intent(inout) :: degree_distribution(:)
                integer :: i, max_degree
                real :: cumulative_sum
                real, intent(inout) :: ccdf(:)

                do i = 1, N
                        degree_distribution(D(i)) = degree_distribution(D(i)) + 1
                end do

                max_degree = size(degree_distribution)
                
                !do i = 1, max_degree
                !        degree_distribution(i) = degree_distribution(i)/max_degree
                !end do

                cumulative_sum = 0.0
                
                do i = max_degree, 1, -1
                        cumulative_sum = cumulative_sum + real(degree_distribution(i))/real(N)
                        ccdf(i) = cumulative_sum
                end do
        end subroutine   
