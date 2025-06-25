! Sohan Navarro Costa

!include 'subroutines.f90'

program main
        use subroutines

        implicit none
        character(50) :: filename, output_degree_list, output_distribution, output_cum_distribution, output_annd, output_clustering
        character :: dumb
        real :: average_degree, global_cc, knn_max
        integer :: E, N, i, skip_lines, io, n_deg, min_deg, max_deg, max_degree_dist
        integer, allocatable :: V(:), D(:), start_pointer(:), degree_distribution(:), array_degrees(:)
        real, allocatable :: ccdf(:), knn(:), clustering(:)

        ! Assignment 1

        !filename = './clean_network.dat'
        !filename = './subelj_euroroad/out.subelj_euroroad_euroroad'
        filename = './out.petster-friendships-hamster-uniq'
        open(1, file = filename)
        
        N = 0
        skip_lines = 1 

        do i = 1, skip_lines
                read(1, *, iostat = io)
        end do
        do i = 1, skip_lines
                read(1, *, iostat = io) dumb, E, N
        end do

        allocate(D(N))
        allocate(V(2*E))
        allocate(start_pointer(N))

        call generate_vectors_wrong(1, D, V, N, E, start_pointer, skip_lines)
        
        average_degree = 2*real(E)/real(N)
        
        print*, 'Number of nodes = ', N
        print*, 'Number of edges = ', E
        print*, '<k> = ', average_degree
        print*, 'Degree list: ', D
        
        ! Assignment 2
        
        allocate(degree_distribution(minval(D):maxval(D)))
        allocate(ccdf(minval(D):maxval(D)))
        
        degree_distribution = 0
        ccdf = 0.0

        call obtain_degree_distributions(D, N, degree_distribution, ccdf)
        
        output_degree_list = './results/degree_list.dat'        
        output_distribution = './results/degree_distribution.dat'
        output_cum_distribution = './results/cum_degree_distribution.dat'
        
        open(2, file = output_distribution)
        open(3, file = output_cum_distribution)
        open(6, file = output_degree_list)

        do i = 1, N
                write(6, *) D(i)
        end do

        min_deg = minval(D)
        max_deg = maxval(D)
        n_deg = max_deg - min_deg + 1

        allocate(array_degrees(n_deg))
        array_degrees = [(min_deg + i - 1, i = 1, n_deg)]
        
        max_degree_dist = maxval(degree_distribution)

        do i = 1, n_deg
                write(2, *) array_degrees(i), real(degree_distribution(i))/real(max_degree_dist)
                write(3, *) array_degrees(i), ccdf(i)
        end do
        
        allocate(knn(n_deg))
        call obtain_annd(N, D, V, start_pointer, degree_distribution, knn)
        
        output_annd = './results/knn.dat'
        open(4, file = output_annd)
        
        knn_max = maxval(knn)

        do i = 1, n_deg
                write(4, *) array_degrees(i), knn(i)/knn_max
        end do

        allocate(clustering(n_deg))
        call obtain_clustering(D, V, N, start_pointer, degree_distribution, clustering)

        output_clustering = './results/clustering.dat'
        open(5, file = output_clustering)
        
        do i = 2, n_deg
                write(5, *) array_degrees(i), clustering(i)
        end do        
        
        call obtain_clustering_coefficient(N, D, V, start_pointer, global_cc)
        open(10, file = './results/general_results.dat')
        write(10, *) 'N, E, k_max, k_min, <k>, C'
        write(10, *) N, E, max_deg, min_deg, average_degree, global_cc
        close(2)
        close(3)
        close(4)
        close(5)
        close(6)
        close(10)
end program

