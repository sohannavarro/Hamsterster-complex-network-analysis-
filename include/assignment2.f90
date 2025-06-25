subroutine obtain_annd(N, D, V, start_pointer, degree_distribution, knn)
                implicit none
                integer, intent(in) :: N, V(:), D(:), start_pointer(:), degree_distribution(:)
                real, intent(inout) :: knn(:)  ! knn is indexed by degree, size = n_deg
                integer :: i, j, start_index, end_index, neighbor, current_degree
                real :: sum_knn(size(knn)), count_knn(size(knn))

                sum_knn = 0.0
                count_knn = 0.0

                do i = 1, N
                        current_degree = D(i)
                        if (current_degree == 0) cycle  ! Skip nodes with degree 0

                        start_index = start_pointer(i)
                        if (i < N) then
                                end_index = start_pointer(i+1) - 1
                        else
                                end_index = size(V)  ! Handle last node
                        end if
                        !print*, 'Index: ', i
                        !print*, 'Degree: ', current_degree
                        !print*, 'For index ',i,' the start index for V is: ', start_index,' and the end index is: ',end_index
                        !print*, 'V(',i,') = ',V()
                        ! Sum neighbor degrees for this node

                        do j = start_index, end_index
                                neighbor = V(j)
                                !print*, 'Neighbor = ', neighbor
                                !print*, 'V(',j,') = ',V(j)
                                if (neighbor .eq. 0) then
                                        print*, 'Error at element V(',j,')'
                                        cycle
                                end if
                                sum_knn(current_degree) = sum_knn(current_degree) + real(D(neighbor))
                        end do

                        ! Count how many nodes contribute to this degree
                        count_knn(current_degree) = count_knn(current_degree) + 1.0
                end do

    ! Compute average knn(k) for each degree k
                do i = 1, size(knn)
                        if (count_knn(i) > 0.0) then
                        knn(i) = sum_knn(i) / (count_knn(i) * real(i))
                        else
                        knn(i) = 0.0  ! Avoid division by zero
                        end if
                end do
        end subroutine
subroutine obtain_clustering(D, V, N, start_pointer, degree_distribution, clustering)
                implicit none
                integer, intent(in) :: D(:), V(:), N, start_pointer(:), degree_distribution(:)
                real, intent(inout) :: clustering(:)
                integer :: i, degree, triangles, n_deg
                real :: possible_triangles
                real, allocatable :: sum_clustering(:), count_nodes(:)

                n_deg = size(degree_distribution)

                allocate(sum_clustering(n_deg))
                allocate(count_nodes(n_deg))
                triangles = 0
                sum_clustering = 0
                do i = 1, N
                        degree = D(i)
                        if (degree .ge. 2 .and. degree_distribution(degree) .ne. 0) then
                                triangles = 0
                                call count_triangles(i, D, V, N, start_pointer, triangles)

                                possible_triangles = degree*(degree - 1)/2.0
                                sum_clustering(degree) = sum_clustering(degree) + real(triangles)/possible_triangles
                                !if (triangles .gt. 0) then
                                count_nodes(degree) = count_nodes(degree) + 1
                                !end if
                        end if
                end do

                do i = 2, n_deg

                        clustering(i) = sum_clustering(i)/count_nodes(i)
                end do

        end subroutine
subroutine count_triangles(ind, D, V, N, start_pointer, triangles)
  integer, intent(in) :: ind, D(:), V(:), N, start_pointer(:)
  integer, intent(inout) :: triangles
  integer :: i, j, k, ptr1, end1, neighbor1, neighbor2, ptr2, end2

  triangles = 0
  ptr1 = start_pointer(ind)
  end1 = ptr1 + D(ind) - 1
  !print*, start_pointer(1738)
  do i = ptr1, end1
    
    neighbor1 = V(i)
    !print*, start_pointer
    !print*, 'Neighbor ', i, ' of node ',ind
    if (neighbor1 == ind) cycle

    ptr2 = start_pointer(neighbor1)
    end2 = ptr2 + D(neighbor1) - 1

    do j = i + 1, end1
      neighbor2 = V(j)
      if (neighbor2 == ind .or. neighbor2 == neighbor1) cycle

      ! Directly check adjacency (replaces 'are_connected')
      do k = ptr2, end2
        if (V(k) == neighbor2) then
          triangles = triangles + 1
          exit
        end if
      end do
    end do
  end do
end subroutine

