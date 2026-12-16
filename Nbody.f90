! Main program - automates multiple N-body simulations
PROGRAM n_body_master
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    INTEGER :: nsims, i
    REAL(dp) :: munit, runit, vunit, tunit

    ! Some adjustable values
    nsims = 1 ! Number of simulations to run
    munit = 1.99e30_dp ! Equal to one N-body mass unit (which is currently set to one solar mass)
    runit = 3.086e16_dp ! Equal to one N-body length unit (which is currently set to one parsec)

    ! Get velocity unit in km/s and time unit in Myr
    CALL n_body_conversion(munit, runit, tunit, vunit)

    ! Run N-body simulations by repeatedly calling n_body_simulation(n, ndims, initialConditions, tunit, vunit)
    ! n - number of objects
    ! ndims - number of dimensions (probably should always be 3)
    ! initialConditions - an integer used to determine which setup subroutine to use
    ! tunit - N-body time unit in Myr
    ! vunit - N-body velocity unit in km/s
    ! Currently available initial conditions are:
    ! 1 - Plummer sphere
    ! 2 - Figure of eight test (assumes n=3)
    ! If any integer that is not listed above is used, the program will default to the Plummer sphere setup
    DO i=1,nsims
        CALL n_body_simulation(3, 3, 2, tunit, vunit)
    END DO

END PROGRAM n_body_master

! One full simulation
SUBROUTINE n_body_simulation(n, ndims, initialConditions, tunit, vunit)
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    INTEGER, INTENT(IN) :: n, ndims, initialConditions
    REAL(dp), INTENT(IN) :: tunit, vunit
    INTEGER :: maxPower, nPossdts, sync, i, j, k, timestepNum, levels(1:n), trialLevel
    LOGICAL :: occupied
    REAL(dp) :: tLim, tWrite, eta, EerrLim, desiredVirRat, dtBase, twopi, reciplog2, dtMin, closeThreshold, recip6
    REAL(dp) :: pos(1:ndims, 1:n), vel(1:ndims, 1:n), acc(1:ndims, 1:n), jrk(1:ndims, 1:n), snp(1:ndims, 1:n), crk(1:ndims, 1:n)
    REAL(dp) :: endPos(1:ndims, 1:n), endVel(1:ndims, 1:n), interPos(1:ndims, 1:n), interVel(1:ndims, 1:n), accPred(1:ndims, 1:n), jrkPred(1:ndims, 1:n)
    REAL(dp) :: comPos(1:ndims), comVel(1:ndims), m(1:n), Ek, Ep, E0, E, Eerr, virRat, mTot
    REAL(dp) :: dist2, vmag2, amag2, jmag2, smag2, cmag2, dr(1:ndims), dv(1:ndims), dist, dist3, dist5, vdotr
    REAL(dp) :: t, tcount, timeSinceLast(1:n), dtOpt, dt, dt2, dt3
    REAL(dp) :: Ebin, rcrossv(1:3), Lbin2, mbin, ecc, sma, period, origDists(1:n), vmags(1:n)
    

    OPEN(7, file='xpositions.txt', status='replace')
    OPEN(8, file='ypositions.txt', status='replace')
    OPEN(9, file='zpositions.txt', status='replace')
    OPEN(10, file='xvelocities.txt', status='replace')
    OPEN(11, file='yvelocities.txt', status='replace')
    OPEN(12, file='zvelocities.txt', status='replace')
    OPEN(13, file='origin_dists.txt', status='replace')
    OPEN(14, file='velocity_magnitudes.txt', status='replace')
    OPEN(15, file='energy_error.txt', status='replace')
    OPEN(16, file='binary_properties.txt', status='replace') ! Format is "object i, object j, eccentricity, distance, semi-major axis, period, time"
    OPEN(17, file='diagnostics.txt', status='replace') ! For bugfixing

    ! Adjustable values (can be changed)
    tLim = 1.e2_dp / tunit
    tWrite = 1.e-1_dp / tunit
    eta = 1.e-5_dp
    EerrLim = 1.e-5_dp
    desiredVirRat = 1._dp
    dtBase = 1.e-7_dp ! Hardcoded for now but I may make it able to change based on the initial conditions at some point. It should NOT change for a given simulation
                      ! while that simulation is running
    closeThreshold = 1.e-2_dp
    maxPower = 8
    recip6 = 1._dp / 6._dp

    ! Constants (do not change these)
    twopi = 8._dp * ATAN(1._dp)
    reciplog2 = 1._dp / LOG(2._dp)
    nPossdts = 1 + (2 * maxPower)
    sync = 2**(2*maxPower)
    dtMin = dtBase * (2._dp**(-1._dp * maxPower))

    ! Initial conditions
    IF (initialConditions == 2) THEN
        CALL setup_fig_eight(pos, vel, m) ! Assumes n=3
    ELSE
        CALL setup_plummer(n, pos, vel, m)
    END IF

    ! Scale velocities to a specific virial ratio (do NOT do this for the figure-of-eight test)
    IF (initialConditions /= 2) THEN
        Ek = 0._dp
        Ep = 0._dp
        DO i=1,n
            vmag2 = 0._dp
            DO k=1,ndims
                vmag2 = vmag2 + (vel(k,i)**2)
            END DO
            Ek = Ek + (m(i) * vmag2)
        END DO
        Ek = Ek * 0.5_dp ! Can just divide by 2 afterwards as the factor of 1/2 is common for all terms in the total KE. Technically this line is actually redundant at
                         ! the moment because the virial ratio uses 2Ek, so there is no need to divide by 2 if I am just going to multiply by 2 afterwards, but I am
                         ! leaving it in anyway so that I don't risk forgetting that the value of Ek used here would actually be 2Ek

        DO i=1,n-1
            DO j=i+1,n ! Avoids double-counting pairs of objects
                dist2 = 0._dp
                DO k=1,ndims
                    dist2 = dist2 + ((pos(k,i) - pos(k,j))**2)
                END DO
                Ep = Ep - ((m(i) * m(j)) / SQRT(dist2))
            END DO
        END DO

        virRat = (2._dp * Ek) / ABS(Ep)
        vel(:,:) = vel(:,:) * SQRT(desiredVirRat / virRat)
    END IF

    ! Moving to COM frame
    mTot = 0._dp
    comPos = 0._dp
    comVel = 0._dp
    DO i=1,n
        mTot = mTot + m(i)
        comPos(:) = comPos(:) + (m(i) * pos(:,i))
        comVel(:) = comVel(:) + (m(i) * vel(:,i))
    END DO

    comPos = comPos / mTot
    comVel = comVel / mTot

    DO i=1,n
        pos(:,i) = pos(:,i) - comPos(:)
        vel(:,i) = vel(:,i) - comVel(:)
    END DO

    ! Initial total energy
    ! Some of this (the potential energy) is recalculating something that has already been calculated if the initial conditions are not the figure-of-eight test
    ! The kinetic energy has also been partially calculated in those cases, but if re-used it would need to be scaled as the velocities will have been scaled
    ! It is fine to recalculate these values fully as it doesn't take too much time and is easier to code this way
    Ek = 0._dp 
    Ep = 0._dp
    DO i=1,n
        vmag2 = 0._dp
        DO k=1,ndims
            vmag2 = vmag2 + (vel(k,i)**2)
        END DO
        Ek = Ek + (m(i) * vmag2)
    END DO
    Ek = Ek * 0.5_dp ! Unlike the equivalent line used when calculating the virial ratio, this line of code is NOT redundant as the kinetic energy is notsubsequently
                     ! multiplied by 2

    DO i=1,n-1
        DO j=i+1,n
            dist2 = 0._dp
            DO k=1,ndims
                dist2 = dist2 + ((pos(k,i) - pos(k,j))**2)
            END DO
            Ep = Ep - ((m(i) * m(j)) / SQRT(dist2))
        END DO
    END DO

    E0 = Ek + Ep

    ! Initialising the time-related variables
    t = 0._dp
    tcount = tWrite ! Forces a file write at the start of the simulation
    timestepNum = sync ! Starts at a fully synchronised timestep, could also start with timestepNum=0 but would need to change the first IF statement of the main DO loop
    timeSinceLast = 0._dp

    ! Quickly getting initial timestep lengths for each object using just the acceleration and jerk
    DO i=1,n
        acc(:,i) = 0._dp
        jrk(:,i) = 0._dp
        DO j=1,n
            IF (i==j) CYCLE
            dist2 = 0._dp 
            vdotr = 0._dp
            dr(:) = pos(:,i) - pos(:,j)
            dv(:) = vel(:,i) - vel(:,j)
            DO k=1,ndims
                dist2 = dist2 + (dr(k)**2)
                vdotr = vdotr + (dv(k) * dr(k))
            END DO
            dist = SQRT(dist2)
            dist3 = dist**3
            dist5 = dist**5
            acc(:,i) = acc(:,i) - ((m(j) * dr(:)) / dist3)
            jrk(:,i) = jrk(:,i) - (m(j) * ((dv(:) / dist3) - ((3._dp * vdotr * dr(:)) / dist5)))
        END DO
        amag2 = 0._dp
        jmag2 = 0._dp
        DO k=1,ndims
            amag2 = amag2 + (acc(k,i)**2)
            jmag2 = jmag2 + (jrk(k,i)**2)
        END DO
        dtOpt = eta * SQRT(amag2 / jmag2) ! eta * amag/jmag
        CALL timestep_length(nPossdts, maxPower, dtBase, dtOpt, levels(i)) ! No need to check whether a move to a given level is allowed as it this is just getting the
                                                                           ! initial timestep lengths for each object
    END DO

    ! The following is assumed at the start of the first timestep
    endPos = pos
    endVel = vel

    ! Main loop
    ! Each run through the loop is one timestep of the shortest possible length
    DO
        ! Energy error, binary checks and file outputs
        ! Using endPos and endVel throughout as pos and vel are only set to the start-of-current timestep values when that object is about to have its position
        ! and velocity updated
        IF (timestepNum == sync) THEN
            
            timestepNum = 0 ! Resetting the integer time. Setting to zero means that the IF statements involving MODULO will all work as intended
                            ! An integer time of sync means the same thing as an integer time of zero
                            ! The integer time will be incremented at the end of the main DO loop
            ! Binary checks

            DO i=1,n-1
                DO j=i+1,n
                    dist2 = 0._dp
                    DO k=1,ndims
                        dist2 = dist2 + ((endPos(k,i) - endPos(k,j))**2)
                    END DO
                    dist = SQRT(dist2)

                    IF (dist <= closeThreshold) THEN
                        ! Close encounter - worth checking if bound
                        Ebin = 0._dp

                        ! KE of objects i and j
                        vmag2 = 0._dp
                        DO k=1,ndims
                            vmag2 = vmag2 + (endVel(k,i)**2)
                        END DO
                        Ebin = Ebin + (m(i) * vmag2) ! Multiply by 1/2 after KE of object j has been calculated

                        vmag2 = 0._dp
                        DO k=1,ndims
                            vmag2 = vmag2 + (endVel(k,j)**2)
                        END DO
                        Ebin = Ebin + (m(j) * vmag2)
                        Ebin = Ebin * 0.5_dp ! Can multiply by 1/2 here as Ebin only contains KE terms at this point

                        ! Potential energy
                        Ebin = Ebin - ((m(i) * m(j)) / dist)

                        IF (Ebin <= 0._dp) THEN
                            ! Bound (or parabolic if exactly equal to zero) - probably a binary
                            rcrossv(1) = ((endPos(2,i) - endPos(2,j)) * (endVel(3,i) - endVel(3,j))) - ((endPos(3,i) - endPos(3,j)) * (endVel(2,i) - endVel(2,j)))
                            rcrossv(2) = ((endPos(3,i) - endPos(3,j)) * (endVel(1,i) - endVel(1,j))) - ((endPos(1,i) - endPos(1,j)) * (endVel(3,i) - endVel(3,j)))
                            rcrossv(3) = ((endPos(1,i) - endPos(1,j)) * (endVel(2,i) - endVel(2,j))) - ((endPos(2,i) - endPos(2,j)) * (endVel(1,i) - endVel(1,j)))

                            Lbin2 = 0._dp
                            mbin = m(i) + m(j)
                            DO k=1,ndims
                                Lbin2 = Lbin2 + (((m(i) * m(j) * rcrossv(k)) / mbin)**2)
                            END DO
                            ecc = SQRT(1._dp + ((2._dp * mbin * Lbin2 * Ebin) / ((m(i) * m(j))**3)))
                            IF (Ebin == 0._dp) THEN
                                ! Parabolic encounter - doesn't have a period or semi-major axis so I am setting these to zero to make them obvious in the output files
                                sma = 0._dp
                                period = 0._dp
                            ELSE
                                sma = -1._dp * ((m(i) * (m(j)**2)) / (2._dp * mbin * Ebin))
                                period = (twopi / SQRT(mbin)) * ((-1._dp * ((m(i) * m(j)) / (2._dp * Ebin)))**1.5_dp)
                            END IF
                            WRITE(16,*) i, j, ecc, dist, sma, period*tunit, t*tunit
                        END IF
                    END IF                                                  
                END DO
            END DO

            IF (tcount >= tWrite) THEN

                ! Energy error, origin distances and velocity magnitudes
                Ek = 0._dp
                Ep = 0._dp
                
                DO i=1,n
                    dist2 = 0._dp
                    vmag2 = 0._dp
                    DO k=1,ndims
                        dist2 = dist2 + (endPos(k,i)**2)
                        vmag2 = vmag2 + (endVel(k,i)**2)
                    END DO
                    origDists(i) = SQRT(dist2)
                    vmags(i) = SQRT(vmag2)
                    Ek = Ek + (m(i) * vmag2)
                END DO

                Ek = Ek * 0.5_dp

                DO i=1,n-1
                    DO j=i+1,n
                        dist2 = 0._dp
                        DO k=1,ndims
                            dist2 = dist2 + ((endPos(k,i) - endPos(k,j))**2)
                        END DO
                        Ep = Ep - ((m(i) * m(j)) / SQRT(dist2))
                    END DO
                END DO

                E = Ek + Ep
                Eerr = (E-E0)/E0

                WRITE(6,*) Eerr, t*tunit, levels
                WRITE(7,*) endPos(1,:)
                WRITE(8,*) endPos(2,:)
                WRITE(9,*) endPos(3,:)
                WRITE(10,*) endVel(1,:)*vunit
                WRITE(11,*) endVel(2,:)*vunit
                WRITE(12,*) endVel(3,:)*vunit
                WRITE(13,*) origDists(:)
                WRITE(14,*) vmags(:)*vunit
                WRITE(15,*) Eerr, t*tunit

                IF ((ABS(Eerr) >= EerrLim) .OR. (t >= tLim)) THEN
                    EXIT ! End the simulation
                END IF
                tcount = tcount - tWrite
            END IF
        END IF

        ! Interpolation - based on acceleration and jerk of each object
        DO i=1,n
            IF (timeSinceLast(i) == 0._dp) THEN
                ! The values in pos and vel are only set to the end-of-previous-timestep positions and velocities for a given object when that object is
                ! about to have its positions and velocities updated. This means that endPos and endVel will be storing the current positions and velocities for all
                ! objects that will be considered on this timestep
                interPos(:,i) = endPos(:,i)
                interVel(:,i) = endVel(:,i)
            ELSE
                dt = timeSinceLast(i)
                dt2 = dt**2
                dt3 = dt**3
                interPos(:,i) = pos(:,i) + (vel(:,i) * dt) + (0.5_dp * acc(:,i) * dt2) + (recip6 * jrk(:,i) * dt3)
                interVel(:,i) = vel(:,i) + (acc(:,i) * dt) + (0.5_dp * jrk(:,i) * dt2)
            END IF

            timeSinceLast(i) = timeSinceLast(i) + dtMin ! Increasing timeSinceLast for all objects here as it is not needed again this timestep
                                                        ! It will be reset to zero for objects that are being considered on this timestep later on in the main DO loop
        END DO


        ! Motion calculations
        DO i=1,nPossdts
            IF (MODULO(timestepNum, (2**(i-1))) == 0) THEN
                ! The above condition means that a longer timestep of a give length synchronises with the shortest possible timestep length on this timestep.
                ! Objects with the given longer timestep length will have their positions and velocities updated.
                ! The 2**(i-1) becomes 1 for i=1, and 2**(nPossdts-1) for i=nPossdts. The value of nPossdts is just 1+(2*maxPower), so for i=nPossdts we get
                ! 2**(2*maxPower), which is just sync, which is what it should be

                ! Timestep subroutine is timestep(n, ndims, dtBase, level, levels, m, endPos, endVel, interPos, interVel, acc, jrk, accPred, jrkPred, snp, crk)
                occupied = .false. ! Assume false by default

                DO j=1,n
                    IF (levels(j) == (i-1-maxPower)) THEN
                        pos(:,j) = endPos(:,j)
                        vel(:,j) = endVel(:,j)
                        occupied = .true.
                    END IF
                END DO

                IF (occupied) THEN
                    CALL timestep(n, ndims, dtBase, (i-1-maxPower), levels, m, endPos, endVel, interPos, interVel, acc, jrk, accPred, jrkPred, snp, crk)
                END IF

            ELSE
                EXIT ! If a given timestep length does not synchronise with the shortest possible timestep length, then none of the timestep lengths longer than it will
                     ! synchronise either, so there is no need to check the longer timestep lengths
            END IF
        END DO

        ! Updating timestep lengths
        DO i=1,n
            amag2 = 0._dp
            jmag2 = 0._dp
            smag2 = 0._dp
            cmag2 = 0._dp
            DO k=1,ndims
                amag2 = amag2 + (acc(k,i)**2)
                jmag2 = jmag2 + (jrk(k,i)**2)
                smag2 = smag2 + (snp(k,i)**2)
                cmag2 = cmag2 + (crk(k,i)**2)
            END DO
            dtOpt = eta * (SQRT(amag2 * smag2) + jmag2) ! This looks different to the Aarseth (1985) criterion but it does the exact same thing
            dtOpt = dtOpt / (SQRT(jmag2 * cmag2) + smag2)
            dtOpt = SQRT(dtOpt)
            CALL timestep_length(nPossdts, maxPower, dtBase, dtOpt, trialLevel)
            WRITE(17,*) dtOpt, amag2, jmag2, smag2, cmag2

            ! Timestep length changing rules:
            ! Only change timestep length when the start of the next timestep of the target length synchronises with the start of the next timestep of current length
            ! Only increase timestep length by a maximum of a factor of 2 at once (decreasing can be done as many times as needed though)

            IF (trialLevel < levels(i)) THEN
                ! Due to the consistent ratio between each timestep length, if a given timestep length has a timestep that starts at a given point, all shorter timestep
                ! lengths will also have a timestep that starts at that same point. This means that as long as the current timestep length synchronises with the shortest
                ! possible timestep length, then a move to a shorter timestep length is allowed as the target timestep length will also synchronise
                ! The synchronisation check needs to be slightly different when moving to a longer timestep (see the ELSE IF part of this IF statement)

                IF (MODULO((timestepNum+1), (2**(maxPower+levels(i)))) == 0) THEN
                    ! The above condition checks whether the current timestep length and the shortest possible timestep length synchronise at the start of
                    ! the next timestep (hence the timestepNum+1). The number of shortest possible timestep lengths per current timestep length is just the ratio
                    ! between their multipliers, which is 2^levels(i)/2^-maxPower, which becomes 2^(levels(i)+maxPower)
                    levels(i) = trialLevel
                END IF

            ELSE IF (trialLevel > levels(i)) THEN
                ! Not using an ELSE statement because I don't want the following to happen if trialLevel==levels(i). When that is the case, no change will be made to
                ! levels(i) regardless

                ! When moving to a longer timestep length, the target timestep length will not necessarily synchronise with the current timestep length whenever the
                ! current timestep length synchronises with the shortest possible timestep length. However, the current and target timestep lengths will always
                ! synchronise whenever the target timestep length synchronises with the shortest possible timestep length, so instead the code checks for synchronisation
                ! in this way instead

                IF (MODULO((timestepNum+1), (2**(maxPower+trialLevel))) == 0) THEN
                    ! This condition is similar to the case where trialLevel < levels(i), but with the target level used instead of the current level
                    levels(i) = levels(i) + 1 ! Remember the timestep length for a given particle can only increase by at most a factor of 2 each timestep
                                              ! trialLevel will never be greater than levels(i) if levels(i) has the maximum allowed value, so it is fine to
                                              ! increase levels(i) by 1 here
                END IF
            END IF
        END DO

        ! Time incrementation
        t = t + dtMin ! dtMin is the minimum timestep length. Increasing t by dtMin each time the main DO loop is run through is correct because
                      ! one run of the main DO loop corresponds to one minimum-length timestep. Longer timesteps will occur on some but not all runs of the main DO loop
        tcount = tcount + dtMin
        timestepNum = timestepNum + 1
    END DO

    RETURN

END SUBROUTINE n_body_simulation

! Subroutine that performs a single timestep of a given length for some or all of the objects
SUBROUTINE timestep(n, ndims, dtBase, level, levels, m, endPos, endVel, interPos, interVel, acc, jrk, accPred, jrkPred, snp, crk)
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    INTEGER, INTENT(IN) :: n, ndims, levels(1:n), level
    REAL(dp), INTENT(IN) :: m(1:n), dtBase, interPos(1:ndims, 1:n), interVel(1:ndims, 1:n)
    REAL(dp), INTENT(INOUT) :: endPos(1:ndims, 1:n), endVel(1:ndims, 1:n), acc(1:ndims, 1:n), jrk(1:ndims, 1:n), accPred(1:ndims, 1:n), jrkPred(1:ndims, 1:n)
    REAL(dp), INTENT(INOUT) :: snp(1:ndims, 1:n), crk(1:ndims, 1:n)
    INTEGER :: i, j, k
    REAL(dp) :: dt, dt2, dt3, dt4, dt5, recipdt2, recipdt3, recip6, recip24, recip120, dr(1:ndims), dv(1:ndims), vdotr, dist, dist2, dist3, dist5

    dt = dtBase * (2._dp**level)
    dt2 = dt**2
    dt3 = dt**3
    dt4 = dt**4
    dt5 = dt**5
    recipdt2 = 1._dp / dt2
    recipdt3 = 1._dp / dt3
    recip6 = 1._dp / 6._dp
    recip24 = 1._dp / 24._dp
    recip120 = 1._dp / 120._dp

    DO i=1,n
        IF (levels(i) /= level) CYCLE ! Object not on this timestep length
        acc(:,i) = 0._dp
        jrk(:,i) = 0._dp
        DO j=1,n
            IF (i==j) CYCLE
            dr(:) = interPos(:,i) - interPos(:,j)
            dv(:) = interVel(:,i) - interVel(:,j)
            dist2 = 0._dp
            vdotr = 0._dp
            DO k=1,ndims
                dist2 = dist2 + (dr(k)**2)
                vdotr = vdotr + (dv(k) * dr(k))
            END DO
            dist = SQRT(dist2)
            dist3 = dist**3
            dist5 = dist**5
            acc(:,i) = acc(:,i) - ((m(j) * dr(:)) / dist3)
            jrk(:,i) = jrk(:,i) - (m(j) * ((dv(:) / dist3) - ((3._dp * vdotr * dr(:)) / dist5)))
        END DO
        ! Predicted positions and velocities (before snap and crackle are accounted for)
        ! acc and jrk are assumed to take on the values of accPred and jrkPred from the previous timestep
        endPos(:,i) = endPos(:,i) + (endVel(:,i) * dt) + (0.5_dp * acc(:,i) * dt2) + (recip6 * jrk(:,i) * dt3)
        endVel(:,i) = endVel(:,i) + (acc(:,i) * dt) + (0.5_dp * jrk(:,i) * dt2) ! Velocity must be updated AFTER position
    END DO

    ! Predicted accelerations and jerks at the predicted positions and velocities. Also includes the snap and crackle calculations
    ! This should not be in the above DO loop as endPos and endVel need to be updated for all relevant objects (those on this timestep length) before calculating the
    ! predicted accelerations and jerks
    ! Positions and velocities are NOT reinterpolated
    DO i=1,n
        IF (levels(i) /= level) CYCLE
        accPred(:,i) = 0._dp
        jrkPred(:,i) = 0._dp
        DO j=1,n
            IF (i==j) CYCLE
            dist2 = 0._dp
            vdotr = 0._dp
            IF (levels(j) == level) THEN
                ! Position and velocity of j would be in endPos and endVel in this case
                dr(:) = endPos(:,i) - endPos(:,j)
                dv(:) = endVel(:,i) - endVel(:,j)
            ELSE
                ! Position and velocity of j would be in interPos and interVel in this case
                dr(:) = endPos(:,i) - interPos(:,j)
                dv(:) = endVel(:,i) - interVel(:,j)
            END IF

            DO k=1,ndims
                dist2 = dist2 + (dr(k)**2)
                vdotr = vdotr + (dv(k) * dr(k))
            END DO
            dist = SQRT(dist2)
            dist3 = dist**3
            dist5 = dist**5
            accPred(:,i) = accPred(:,i) - ((m(j) * dr(:)) / dist3)
            jrkPred(:,i) = jrkPred(:,i) - (m(j) * ((dv(:) / dist3) - ((3._dp * vdotr * dr(:)) / dist5)))
        END DO

        ! Note that snp and crk do not need to be reset to zero as they are not calculated through iteration
        snp(:,i) = -1._dp * (recipdt2 * ((6._dp * (acc(:,i) - accPred(:,i))) + (dt * ((4._dp * jrk(:,i)) + (2._dp * jrkPred(:,i))))))
        crk(:,i) = recipdt3 * ((12._dp * (acc(:,i) - accPred(:,i))) + (6._dp * dt * (jrk(:,i) + jrkPred(:,i))))
    END DO

    ! Correcting positions and velocities
    ! Also updates acc and jrk so that they don't need to be recalculated repeatedly. It is safe to assume acc=accPred and jrk=jrkPred
    ! Also updates snap so that the correct values are used to calculate timestep lengths. Would like to update crackle as well but this would need further derivatives
    ! This can't be in the above DO loop as the DO loop would not work as intended if endPos and endVel changed
    DO i=1,n
        IF (levels(i) /= level) CYCLE
        endPos(:,i) = endPos(:,i) + (recip24 * snp(:,i) * dt4) + (recip120 * crk(:,i) * dt5)
        endVel(:,i) = endVel(:,i) + (recip6 * snp(:,i) * dt3) + (recip24 * crk(:,i) * dt4)
        !acc(:,i) = accPred(:,i)
        !jrk(:,i) = jrkPred(:,i)
        snp(:,i) = snp(:,i) + (crk(:,i) * dt)
    END DO

    RETURN
END SUBROUTINE timestep

! Converts an arbitrary timestep length in to one of the allowed timestep length multipliers
SUBROUTINE timestep_length(nPossdts, maxPower, dtBase, dtOpt, levelOpt)
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    INTEGER, INTENT(IN) :: nPossdts, maxPower
    REAL(dp), INTENT(IN) :: dtBase, dtOpt
    INTEGER, INTENT(OUT) :: levelOpt
    INTEGER :: i
    REAL(dp) :: dtRatio, reciplog2, exponent

    reciplog2 = 1._dp / LOG(2._dp)
    dtRatio = dtOpt / dtBase
    exponent = LOG(dtRatio) * reciplog2 ! Base 2 logarithm of dtRatio
    
    IF (exponent < (-1 * maxPower)) THEN
        ! Ideal timestep length is shorter than the shortest allowed timestep length, so just give this object the shortest allowed timestep length
        levelOpt = -1 * maxPower
    ELSE IF (exponent > maxPower) THEN
        ! Ideal timestep length is longer than the longest allowed timestep length, so just give this object the longest allowed timestep length
        levelOpt = maxPower
    ELSE
        DO i=2,nPossdts ! Start from i=2 as the case for i=1 was checked in the first condition of the IF statement
            IF (exponent < (i-1-maxPower)) THEN
                ! exponent is between i-2-maxPower and i-1-maxPower, so the optimal level is i-2-maxPower
                levelOpt = i - 2 - maxPower
                EXIT
            END IF
        END DO
    END IF

    RETURN

END SUBROUTINE timestep_length

    
! Gives the N-body velocity unit in km/s and the time unit in Myr
SUBROUTINE n_body_conversion(munit, runit, tunit, vunit)
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    REAL(dp), INTENT(IN) :: munit, runit
    REAL(dp), INTENT(OUT) :: tunit, vunit
    REAL(dp) :: G, year

    G = 6.67e-11_dp ! Gravitational constant in SI units
    year = 365.24_dp * 86400._dp ! 86400 seconds in a day, 365.24 days in a year
    tunit = SQRT((runit**3) / (G * munit)) / (1.e6_dp * year) ! N-body time unit in Myr (should be about 14.9 Myr)
    vunit = runit / (1.e9_dp * tunit * year) ! N-body velocity unit in km/s. 1 vunit should be (1 pc)/(14.9 Myr), or about (6.56e-2 km/s).
                                             ! The factor of runit/tunit converts from N-body velocity units to m/Myr. The factor of 1/year then converts to m/megasecond.
                                             ! Finally, the factor of 1.e9_dp on the denominator converts to km/s

    RETURN
    
END SUBROUTINE n_body_conversion

! Plummer sphere (3 dimensions only). Method from Aarseth, Hénon and Wielen (1974)
SUBROUTINE setup_plummer(n, pos, vel, m)
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    INTEGER, INTENT(IN) :: n
    INTEGER :: i, seed
    REAL(dp), INTENT(OUT) :: pos(1:3, 1:n), vel(1:3, 1:n), m(1:n)
    REAL(dp) :: ranNum, ranNum2, twopi, twothirds, rad, sqrtr2z2, vesc, root2, q2, gq, vmag
    DOUBLE PRECISION :: ran3


    seed = 242134               ! Seed for the pseudo-random number generator
    twopi = 8._dp * ATAN(1._dp) ! 2 * pi
    ranNum = 0._dp              ! Random number in a uniform distribution between 0 and 1
    ranNum2 = 0._dp             ! Another random number in a uniform distribution between 0 and 1, used when a new random number needs to be generated while the value stored
                                ! in ranNum is also still needed
    twothirds = 2._dp/3._dp     ! 2/3
    rad = 0._dp                 ! Distance of a given object from the origin. Not an array as the generation of initial conditions for a given object only needs the value
                                ! of rad for the object itself
    sqrtr2z2 = 0._dp            ! SQRT(r^2 - z^2). Also stores SQRT(v^2 - v_z^2) as this is value is only needed for a given object once SQRT(r^2 - z^2) is no longer needed
    vesc = 0._dp                ! Escape velocity at a given object's position, which represents the maximum 'allowed' velocity at that position. Not an array for the same
                                ! reasons as rad
    vmag = 0._dp                ! Velocity magnitude of a given object. Not an array for the same reasons as rad
    q2 = 0._dp                  ! q^2, where q = vmag/vesc
    gq = 0._dp                  ! g(q) = q^2 - (1-q^2)^7/2
    root2 = SQRT(2._dp)         ! Square root of 2

    m = 1._dp ! All objects will be 1 solar mass (for now)
    DO i=1,n
        ranNum = ran3(seed)
        rad = SQRT(1._dp/((ranNum**(-1._dp*twothirds)) - 1._dp))
        ranNum = ran3(seed)
        pos(3,i) = rad * (1._dp - (2._dp*ranNum))
        ranNum = ran3(seed) ! Need a different random number for the x and y coordinates to the one used for the z coordinates
        sqrtr2z2 = SQRT((rad**2) - (pos(3,i)**2))
        pos(1,i) = COS(twopi * ranNum) * sqrtr2z2
        pos(2,i) = SIN(twopi * ranNum) * sqrtr2z2
        vesc = root2 * ((1._dp + (rad**2))**(-0.25_dp))
        DO
            ! This will run continuously until a certain condition is met (this avoids having to use GOTO)
            ranNum = ran3(seed)
            q2 = ranNum**2
            gq = q2 * ((1._dp - q2)**3.5_dp)
            ranNum2 = ran3(seed)
            IF ((0.1_dp * ranNum2) < gq) THEN
                EXIT ! This ends the current DO loop (which would otherwise run infinitely)
            END IF
        END DO
        vmag = ranNum * vesc ! Note this uses ranNum, NOT ranNum2
        ranNum = ran3(seed)
        vel(3,i) = vmag * (1._dp - (2._dp*ranNum))
        ranNum = ran3(seed) ! Need a different random number for the x and y velocity components to the one used for the z velocity component
        sqrtr2z2 = SQRT((vmag**2) - (vel(3,i)**2)) ! Reusing this variable name as the value it was set to earlier in the loop is no longer needed at this point
        vel(1,i) = COS(twopi * ranNum) * sqrtr2z2
        vel(2,i) = SIN(twopi * ranNum) * sqrtr2z2
    END DO

    RETURN

END SUBROUTINE setup_plummer

SUBROUTINE setup_fig_eight(pos, vel, m)
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    REAL(dp), INTENT(OUT) :: pos(1:3, 1:3), vel(1:3, 1:3), m(1:3)

    m = 1._dp

    pos(1,1) = 0.9700436_dp
    pos(2,1) = -0.24308753_dp
    pos(1,2) = -1._dp * pos(1,1)
    pos(2,2) = -1._dp * pos(2,1)
    pos(1,3) = 0._dp ! Should already be the case on calling this subroutine, but this line is included on the off chance it isn't the case
    pos(2,3) = 0._dp ! See above comment
    pos(3,:) = 0._dp ! See comment two lines above

    vel(1,1) = 0.466203685_dp
    vel(2,1) = 0.43236573_dp
    vel(1,2) = vel(1,1)
    vel(2,2) = vel(2,1)
    vel(1,3) = -2._dp * vel(1,1)
    vel(2,3) = -2._dp * vel(2,1)
    vel(3,:) = 0._dp ! Should already be the case on calling this subroutine, but this line is included on the off chance it isn't the case

    RETURN

END SUBROUTINE setup_fig_eight

! Pseudo-random number generator (NOT MY OWN CODE)
DOUBLE PRECISION FUNCTION RAN3(IDUM)                                   
  IMPLICIT NONE
  INTEGER idum,iff,k,i,ii,inext,inextp
  DOUBLE PRECISION FAC,mbig,mseed,mz,ma,mj,mk
  PARAMETER (MBIG=4000000., MSEED=1618033., MZ=0., FAC=1./MBIG)
  DIMENSION MA(55)
  SAVE
  DATA IFF/0/
  IF(IDUM<0 .OR. IFF==0)THEN
     IFF=1
     MJ=MSEED-IABS(IDUM)
     MJ=MOD(MJ,MBIG)
     MA(55)=MJ
     MK=1
     DO 100 I=1,54
        II=MOD(21*I,55)
        MA(II)=MK
        MK=MJ-MK
        IF(MK.LT.MZ)MK=MK+MBIG
        MJ=MA(II)
100     CONTINUE
        DO 200 K=1,4
           DO 300 I=1,55
              MA(I)=MA(I)-MA(1+MOD(I+30,55))
              IF(MA(I)<MZ)MA(I)=MA(I)+MBIG
300           CONTINUE
200           CONTINUE
              INEXT=0
              INEXTP=31
              IDUM=1
           ENDIF
           INEXT=INEXT+1
           IF(INEXT==56)INEXT=1
           INEXTP=INEXTP+1
           IF(INEXTP==56)INEXTP=1
           MJ=MA(INEXT)-MA(INEXTP)
           IF(MJ<MZ)MJ=MJ+MBIG
           MA(INEXT)=MJ
           RAN3=MJ*FAC
           RETURN
         END FUNCTION ran3