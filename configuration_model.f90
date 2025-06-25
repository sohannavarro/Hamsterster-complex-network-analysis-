program configuration_model
    implicit none
    character(100) :: degree_file, output_file
    integer, allocatable :: degrees(:), stubs(:), edge_list(:,:), node_degrees(:)
    integer :: N, E, i, j, k, stub_count, unit, io, current_edge, node1, node2
    integer :: max_attempts, attempts, max_repair_attempts, repair_attempts
    real :: random
    logical :: edge_exists, valid_network, valid_pair
    
    ! Parameters
    max_attempts = 1000      ! Maximum attempts to generate valid network
    max_repair_attempts = 100 ! Maximum attempts to repair a single pairing
    
    ! Read input file containing degrees
    degree_file = './results/degree_list.dat'
    output_file = './results/configuration_model_network.dat'

    ! First pass: count nodes and calculate total edges
    open(newunit=unit, file=degree_file, status='old')
    N = 0
    E = 0
    do
        read(unit, *, iostat=io) k
        if (io /= 0) exit
        N = N + 1
        E = E + k
    end do
    E = E / 2  ! Each edge counted twice
    rewind(unit)

    ! Allocate and read degrees
    allocate(degrees(N))
    do i = 1, N
        read(unit, *) degrees(i)
    end do
    close(unit)

    ! Check if total degree is even
    if (mod(sum(degrees), 2) /= 0) then
        print *, "Error: Total degree must be even for configuration model"
        stop
    end if

    ! Create stub list
    stub_count = sum(degrees)
    allocate(stubs(stub_count))
    k = 1
    do i = 1, N
        do j = 1, degrees(i)
            stubs(k) = i
            k = k + 1
        end do
    end do

    ! Main generation loop with multiple attempts
    attempts = 0
    valid_network = .false.
    
    do while (.not. valid_network .and. attempts < max_attempts)
        attempts = attempts + 1
        valid_network = .true.
        
        ! Shuffle stubs using Fisher-Yates algorithm
        do i = stub_count, 2, -1
            call random_number(random)
            j = 1 + floor(i * random)
            k = stubs(i)
            stubs(i) = stubs(j)
            stubs(j) = k
        end do

        ! Create edge list
        allocate(edge_list(2, E))
        current_edge = 0
        i = 1
        
        ! Pair stubs with validation and repair
        pairing_loop: do while (i < stub_count)
            node1 = stubs(i)
            node2 = stubs(i+1)
            
            ! Check for validity of this pair
            valid_pair = .true.
            
            ! Check for self-loops
            if (node1 == node2) then
                valid_pair = .false.
            end if
            
            ! Check for multi-edges (only if no self-loop)
            if (valid_pair) then
                edge_exists = .false.
                do j = 1, current_edge
                    if ((edge_list(1,j) == node1 .and. edge_list(2,j) == node2) .or. &
                        (edge_list(1,j) == node2 .and. edge_list(2,j) == node1)) then
                        edge_exists = .true.
                        exit
                    end if
                end do
                if (edge_exists) valid_pair = .false.
            end if
            
            ! If pair is invalid, try to repair it
            if (.not. valid_pair) then
                repair_attempts = 0
                do while (.not. valid_pair .and. repair_attempts < max_repair_attempts)
                    repair_attempts = repair_attempts + 1
                    
                    ! Find a random stub to swap with
                    call random_number(random)
                    j = 1 + floor((stub_count - i - 1) * random) + i + 1
                    if (j > stub_count) j = stub_count
                    
                    ! Swap stubs
                    k = stubs(i+1)
                    stubs(i+1) = stubs(j)
                    stubs(j) = k
                    
                    ! Re-check the new pair
                    node2 = stubs(i+1)
                    valid_pair = .true.
                    
                    ! Check for self-loops
                    if (node1 == node2) then
                        valid_pair = .false.
                        cycle
                    end if
                    
                    ! Check for multi-edges
                    edge_exists = .false.
                    do j = 1, current_edge
                        if ((edge_list(1,j) == node1 .and. edge_list(2,j) == node2) .or. &
                            (edge_list(1,j) == node2 .and. edge_list(2,j) == node1)) then
                            edge_exists = .true.
                            exit
                        end if
                    end do
                    if (edge_exists) valid_pair = .false.
                end do
                
                ! If we couldn't repair after max attempts, restart
                if (.not. valid_pair) then
                    valid_network = .false.
                    exit pairing_loop
                end if
            end if
            
            ! If we get here, we have a valid pair
            current_edge = current_edge + 1
            edge_list(1, current_edge) = min(node1, node2)
            edge_list(2, current_edge) = max(node1, node2)
            i = i + 2
        end do pairing_loop
        
        ! Verify all edges were paired
        if (valid_network) then
            if (current_edge /= E) then
                valid_network = .false.
            end if
        end if
        
        if (.not. valid_network) then
            deallocate(edge_list)
        end if
    end do

    if (.not. valid_network) then
        print *, "Failed to generate valid network after", max_attempts, "attempts"
        print *, "Consider allowing a few self-loops or multi-edges, or increasing max_attempts"
        stop
    end if

    ! Write output
    open(newunit=unit, file=output_file)
    do i = 1, E
        write(unit, *) edge_list(1,i), edge_list(2,i)
    end do
    close(unit)

    print *, "Configuration model network generated with:"
    print *, " - Nodes:", N
    print *, " - Edges:", E
    print *, " - Self-loops: excluded"
    print *, " - Multi-edges: excluded"
    print *, " - Attempts needed:", attempts
    print *, "Output written to ", output_file

    ! Clean up
    deallocate(degrees, stubs, edge_list)

end program configuration_model
