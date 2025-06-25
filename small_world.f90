!include 'subroutines.f90'

program main
        use subroutines

        implicit none
        real :: avg_deg, clustering_coefficient, beta, log_min, log_max, clustering_coefficient_lattice
        real :: avg_path_length, avg_path_length_lattice
        integer :: average_degree, N, E_old, E, i, j, k_max, k_min, steps_beta 
        character(50) :: datafile_origin_network
        integer, allocatable :: D(:), V(:), start_pointer(:), D_modified(:), V_modified(:), start_pointer_modified(:)
        
        datafile_origin_network = './results/general_results.dat' 
        open(1, file = datafile_origin_network)
        
        read(1, *)
        read(1, *) N, E_old, k_max, k_min, avg_deg
        
        average_degree = ceiling(avg_deg) ! Round up the average degree
        
        !if (average_degree .lt. 4) then
        !       average_degree = 4
        !end if 

        E = N*average_degree/2

        allocate(D(N), D_modified(N))
        allocate(start_pointer(N), start_pointer_modified(N))
        allocate(V(2*E), V_modified(2*E))

        do i = 1, N
                D(i) = average_degree
        end do
        print*, average_degree  
        call generate_neighbors_lattice(N, D, V, start_pointer)
        
        call obtain_clustering_coefficient(N, D, V, start_pointer, clustering_coefficient_lattice)
        call obtain_aspl(N, D, V, start_pointer, avg_path_length_lattice)
        
        log_min = -6.0d0
        log_max = 0.0d0
        steps_beta = 20
       
        open(5, file = './results/SW_to_ER.dat')

        do j = 1, steps_beta
                beta = 10.0d0**(log_min + (log_max - log_min)*(j - 1)/(steps_beta - 1))
                !beta = (j - 1)/(steps_beta - 1)
                
                clustering_coefficient = 0
                call rewiring(N, D, V, start_pointer, real(average_degree), beta, D_modified, V_modified,&
                        start_pointer_modified)
                call obtain_clustering_coefficient(N, D_modified, V_modified, start_pointer_modified,&
                        clustering_coefficient)
                call obtain_aspl(N, D_modified, V_modified, start_pointer, avg_path_length)
                
                !print*, 'C(beta): ', clustering_coefficient
                !print*, 'C(0): ', clustering_coefficient_lattice

                write(5, *) beta, clustering_coefficient/clustering_coefficient_lattice,&
                        avg_path_length/avg_path_length_lattice
        end do
end program
