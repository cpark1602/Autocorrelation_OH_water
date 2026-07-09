! chanbum.park@theochem.ruhr-uni-bochum.de

      ! =====================================================================
      ! OUTER LOOP: Iterate over the correlation lag time (t)
      ! =====================================================================
      do t=0,tcor !! This is the lag time that we print for the correlation
         
         ! Initialize accumulators for Legendre Polynomial sums at current lag t
         mtm01 = 0.d0  ! Accumulator for P1(t) numerator: <u(t0) . u(t0+t)>
         m0m01 = 0.d0  ! Accumulator for P1(t) normalization factor at t=0
         mtm02 = 0.d0  ! Accumulator for P2(t) numerator: <3*(u(t0) . u(t0+t))^2 - 1> / 2
         m0m02 = 0.d0  ! Accumulator for P2(t) normalization factor at t=0
         
         ! =====================================================================
         ! TIME-AVERAGING LOOP: Slide the time origin (t0) across the trajectory
         ! =====================================================================
         do t0=0,t0max !! This zero time varies from 0 to half of the total steps
            
            do i=1,no  !! Loop over all oxygen atoms (solvent water molecules)
               do j=0,1 !! Loop over the 2 hydrogens attached to the current oxygen
                  
                  ! 1. Calculate O-H bond vector at initial time t0
                  oh(1:3) = xh(2*i-j,t0,1:3) - xo(i,t0,1:3)
                  
                  ! Apply Minimum Image Convention (MIC) using Periodic Boundary Conditions (PBC)
                  oh(1:3) = oh(1:3) - boxl(1:3) * anint(oh(1:3)/boxl(1:3))
                  
                  ! Normalize to yield the unit vector u(t0)
                  oh0 = oh / sqrt(dot_product(oh,oh))
                  
                  ! 2. Calculate the same O-H bond vector at the lagged time (t0 + t)
                  oh(1:3) = xh(2*i-j,t0+t,1:3) - xo(i,t0+t,1:3)
                  
                  ! Apply Minimum Image Convention (MIC) at lagged time frame
                  oh(1:3) = oh(1:3) - boxl(1:3) * anint(oh(1:3)/boxl(1:3))
                  
                  ! Normalize to yield the lagged unit vector u(t0+t)
                  oht = oh / sqrt(dot_product(oh,oh))
                  
                  ! 3. Compute dot products (cosines of reorientation angles)
                  ct = dot_product(oht,oh0) ! cos(theta(t)) = u(t0) . u(t0+t)
                  c0 = dot_product(oh0,oh0) ! Baseline at t=0 (should identically equal 1.0)
                  
                  ! 4. Accumulate values for 1st-order Legendre Polynomial: P1 = cos(theta)
                  mtm01 = mtm01 + ct
                  m0m01 = m0m01 + c0
                  
                  ! 5. Accumulate values for 2nd-order Legendre Polynomial: P2 = (3*cos^2(theta) - 1) / 2
                  mtm02 = mtm02 + (3.d0 * ct * ct - 1.d0) * 0.5d0
                  m0m02 = m0m02 + (3.d0 * c0 * c0 - 1.d0) * 0.5d0
                  
               end do ! End Hydrogen loop
            end do    ! End Oxygen loop
         end do       ! End Time origin loop
         
         ! =====================================================================
         ! OUTPUT WRITING: Save normalized profiles out to separate logical channels
         ! =====================================================================
         ! File unit 201: Writes out [Time (ps), Normalized P1 Rotational Correlation]
         write(201,*) real(t,8)*dt, mtm01/m0m01
         
         ! File unit 202: Writes out [Time (ps), Normalized P2 Rotational Correlation]
         write(202,*) real(t,8)*dt, mtm02/m0m02
         
      end do ! End Lag time loop
