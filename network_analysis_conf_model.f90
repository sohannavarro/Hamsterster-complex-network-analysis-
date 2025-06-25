! Sohan Navarro Costa

!include 'subroutines.f90'

program main
        use subroutines

        implicit none
        character(100) :: filename, output_degree_list, output_distribution, output_cum_distribution, output_annd, &
                output_clustering, filename_general
        real :: average_degree, global_cc, knn_max
        integer :: E, N, i, skip_lines, read_lines, n_deg, min_deg, max_deg, max_degree_dist
        integer :: unit_filename, unit_file_general, unit_distribution, unit_cum_distribution, unit_degree_list, &
                unit_annd, unit_clustering, unit_gen_results_conf_model
        integer, allocatable :: V(:), D(:), start_pointer(:), degree_distribution(:), array_degrees(:)
        real, allocatable :: ccdf(:), knn(:), clustering(:)

        ! Assignment 1

        filename_general = './results/general_results.dat'
        filename = './results/configuration_model_network.dat'
        !filename = './out.petster-friendships-hamster-uniq'

        open(newunit = unit_filename, file = filename)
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

        call generate_vectors(unit_filename, D, V, N, E, start_pointer, skip_lines)
        
        average_degree = 2*real(E)/real(N)
        
        print*, 'Number of nodes = ', N
        print*, 'Number of edges = ', E
        print*, '<k> = ', average_degree
        !print*, 'Degree list: ', D
        print*, 'k_max: ', maxval(D)
        print*, 'k_min: ', minval(D)
        
        ! Assignment 2
        
        allocate(degree_distribution(minval(D):maxval(D)))
        allocate(ccdf(minval(D):maxval(D)))
        
        degree_distribution = 0
        ccdf = 0.0
        !print*, D
        print*, V
        print*, 'Size V: ', size(V)
        print*, 'Size D: ', size(D)
        call obtain_degree_distributions(D, N, degree_distribution, ccdf)
        
        output_degree_list = './results/degree_list_configuration_model.dat'        
        output_distribution = './results/degree_distribution_configuration_model.dat'
        output_cum_distribution = './results/cum_degree_distribution_configuration_model.dat'
        
        open(newunit = unit_distribution, file = output_distribution)
        open(newunit = unit_cum_distribution, file = output_cum_distribution)
        open(newunit = unit_degree_list, file = output_degree_list)

        do i = 1, N
                write(unit_degree_list, *) D(i)
        end do
        
        min_deg = minval(D)
        max_deg = maxval(D)
        n_deg = max_deg - min_deg + 1

        allocate(array_degrees(n_deg))
        array_degrees = [(min_deg + i - 1, i = 1, n_deg)]
        
        max_degree_dist = maxval(degree_distribution)

        do i = 1, n_deg
                write(unit_distribution, *) array_degrees(i), real(degree_distribution(i))/real(max_degree_dist)
                write(unit_cum_distribution, *) array_degrees(i), ccdf(i)
        end do
        
        !print*, knn 
        allocate(knn(n_deg))
        !print*, knn
        call obtain_annd(N, D, V, start_pointer, degree_distribution, knn)
        
        output_annd = './results/knn_configuration_model.dat'
        open(newunit = unit_annd, file = output_annd)
        
        knn_max = maxval(knn)

        do i = 1, n_deg
                write(unit_annd, *) array_degrees(i), knn(i)/knn_max
        end do

        allocate(clustering(n_deg))
        call obtain_clustering(D, V, N, start_pointer, degree_distribution, clustering)

        output_clustering = './results/clustering_configuration_model.dat'
        open(newunit = unit_clustering, file = output_clustering)
        
        do i = 2, n_deg
                write(unit_clustering, *) array_degrees(i), clustering(i)
        end do        
        
        call obtain_clustering_coefficient(N, D, V, start_pointer, global_cc)
        open(newunit = unit_gen_results_conf_model, file = './results/general_results_configuration_model.dat')
        write(unit_gen_results_conf_model, *) 'N, E, k_max, k_min, <k>, C'
        write(unit_gen_results_conf_model, *) N, E, max_deg, min_deg, average_degree, global_cc
        
        close(unit_filename)
        close(unit_file_general)
        close(unit_distribution)
        close(unit_cum_distribution)
        close(unit_degree_list)
        close(unit_annd)
        close(unit_clustering)
        close(unit_gen_results_conf_model)        
end program

