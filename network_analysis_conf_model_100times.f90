! Sohan Navarro Costa

!include 'subroutines.f90'

program main
        use subroutines

        implicit none
        character(100) :: filename, output_annd, output_clustering, filename_general, char_realizations
        real :: average_degree, global_cc, knn_max, sum_global_cc
        integer :: E, N, i, skip_lines, read_lines, n_deg, min_deg, max_deg, max_degree_dist
        integer :: unit_filename, unit_file_general, unit_annd, unit_clustering, unit_gen_results_conf_model, realizations, max_realizations
        integer, allocatable :: V(:), D(:), start_pointer(:), degree_distribution(:), array_degrees(:), &
                sum_degree_distribution(:)
        real, allocatable :: ccdf(:), knn(:), clustering(:), sum_ccdf(:), sum_knn(:), sum_clustering(:), &
                avg_knn(:), avg_clustering(:)

        ! Assignment 1

        filename_general = './results/general_results.dat'
        
        realizations = 0
!        sum_clustering = 0
!        sum_degree_distribution = 0
!        sum_ccdf = 0
!        sum_global_cc = 0
!        sum_knn = 0
        max_realizations = 100
        
        ! Read general information
        open(newunit = unit_file_general, file = filename_general)
        
        skip_lines = 1
        read_lines = 1

        do i = 1, skip_lines
                read(unit_file_general, *)
        end do
        
        do i = 1, read_lines
                read(unit_file_general, *) N, E
        end do
        
        allocate(D(N))
        allocate(V(2*E))
        allocate(start_pointer(N))
        
        sum_global_cc = 0

        ! Start reading networks
        do while (realizations .lt. max_realizations)

        realizations = realizations + 1
        print*, realizations
        write(char_realizations, * ) realizations
        filename = './results/realizations/configuration_model_network' // trim(adjustl(char_realizations))  // '.dat'
        open(newunit = unit_filename, file = filename)

        call generate_vectors_wrong(unit_filename, D, V, N, E, start_pointer, skip_lines)
        
        if (any(V .eq. 0)) then
                print*, 'There is an element of V equal to 0!'
        end if

        average_degree = 2*real(E)/real(N)
        
        print*, 'Number of nodes = ', N
        print*, 'Number of edges = ', E
        print*, '<k> = ', average_degree
        print*, 'k_max: ', maxval(D)
        print*, 'k_min: ', minval(D)
        
        ! Assignment 2
        !if (realizations .eq. 1) then
                allocate(degree_distribution(minval(D):maxval(D)), sum_degree_distribution(minval(D):maxval(D)))
                allocate(ccdf(minval(D):maxval(D)), sum_ccdf(minval(D):maxval(D)))
        !end if
        degree_distribution = 0
        ccdf = 0.0
!       
        call obtain_degree_distributions(D, N, degree_distribution, ccdf)
!        
        sum_degree_distribution = sum_degree_distribution + degree_distribution
        sum_ccdf = sum_ccdf + ccdf
        
        min_deg = minval(D)
        max_deg = maxval(D)
        n_deg = max_deg - min_deg + 1
        
        if (realizations .eq. 1) then
                allocate(array_degrees(n_deg))
        end if

        array_degrees = [(min_deg + i - 1, i = 1, n_deg)]
        
        max_degree_dist = maxval(degree_distribution) 
        
        if (realizations .eq. 1) then 
                allocate(knn(n_deg))
                allocate(sum_knn(n_deg))
                sum_knn = 0
        end if

        call obtain_annd(N, D, V, start_pointer, degree_distribution, knn)
  
        knn_max = maxval(knn)
        knn = knn/knn_max

        sum_knn = sum_knn + knn
        
        if (realizations .eq. 1) then
                allocate(clustering(n_deg))
                allocate(sum_clustering(n_deg))
                sum_clustering = 0
        end if
        !print*, sum_clustering
        call obtain_clustering(D, V, N, start_pointer, degree_distribution, clustering)
         
        sum_clustering = sum_clustering + clustering
        !print*, sum_clustering 
        call obtain_clustering_coefficient(N, D, V, start_pointer, global_cc)
        sum_global_cc = sum_global_cc + global_cc
        
        deallocate(degree_distribution, sum_degree_distribution, ccdf, sum_ccdf)

        end do

        ! ##############
        ! Write averages
        ! ##############
        
        ! K_nn
        output_annd = './results/knn_configuration_model_100.dat'
        open(newunit = unit_annd, file = output_annd)
        
        avg_knn = sum_knn/max_realizations

        do i = 1, n_deg
                write(unit_annd, *) array_degrees(i), avg_knn(i)
        end do
        
        close(unit_annd)
        
        ! Clustering
        output_clustering = './results/clustering_configuration_model_100.dat'
        open(newunit = unit_clustering, file = output_clustering)
        
        avg_clustering = sum_clustering!/max_realizations

        do i = 2, n_deg
                write(unit_clustering, *) array_degrees(i), avg_clustering(i)
        end do
        
        ! General results
        open(newunit = unit_gen_results_conf_model, file = './results/general_results_configuration_model_100.dat')
        write(unit_gen_results_conf_model, *) 'N, E, k_max, k_min, <k>, C'
        write(unit_gen_results_conf_model, *) N, E, max_deg, min_deg, average_degree, sum_global_cc/max_realizations
        
        close(unit_filename)
        close(unit_file_general)
        close(unit_clustering)
        close(unit_gen_results_conf_model)        
end program

