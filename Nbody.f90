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
        CALL n_body_simulation(10, 3, 1, tunit, vunit)
    END DO

END PROGRAM n_body_master

! One full simulation
SUBROUTINE n_body_simulation(n, ndims, initialConditions, tunit, vunit)
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    INTEGER, INTENT(IN) :: n, ndims, initialConditions
    REAL(dp), INTENT(IN) :: tunit, vunit
    REAL(dp), ALLOCATABLE, DIMENSION(:) :: dtAllowedMultipliers
    LOGICAL, ALLOCATABLE, DIMENSION(:,:) :: doThisObject
    INTEGER :: i, j, k, timestepNum, maxPower, nPossibleTimestepLengths, sync
    LOGICAL :: encounters(1:n, 1:n), occupied
    REAL(dp) :: twopi, threehalves, reciplog2, tLim, tWrite, eta, EerrLim, desiredVirRat, closeThreshold, dtBase
    REAL(dp) :: t, tcount, dtMin, timestepMultipliers(1:n), timeSinceLast(1:n), dtOpt, trialdt
    REAL(dp) :: m(1:n), pos(1:ndims, 1:n), vel(1:ndims, 1:n), acc(1:ndims, 1:n), jrk(1:ndims, 1:n), snp(1:ndims, 1:n), crk(1:ndims, 1:n)
    REAL(dp) :: endPos(1:ndims, 1:n), endVel(1:ndims, 1:n), comPos(1:ndims), comVel(1:ndims), accPred(1:ndims, 1:n), jrkPred(1:ndims, 1:n)
    REAL(dp) :: origDists(1:n), vmags(1:n), closest(1:2, 1:n), ecc, sma(1:2), period
    REAL(dp) :: dr(1:ndims), dv(1:ndims), rcrossv(1:ndims)
    REAL(dp) :: Ek, Ep, E0, E, Eerr, Ebin, virRat, mTot, mbin, Lbin2
    REAL(dp) :: dist, dist2, vmag2, amag2, jmag2, smag2, cmag2, closestDist, exponent

    ! Variable Definitions (multi-line definitions have blank lines above and below them for ease of reading):
    ! n - number of objects
    ! ndims - number of dimensions (should pretty much always be 3 but I haven't hardcoded it just in case something else is desired)
    ! initialConditions - an integer specifying which setup subroutine should be used (see n_body_master for more information)
    ! tunit - N-body time unit in Myr
    ! vunit - N-body velocity unit in km/s
    ! dtAllowedMultipliers - array storing all of the allowed timestep length multipliers in ascending order
    ! doThisObject - 2D array that stores true/false values depending on whether each object is on a given timestep length

    ! i, j, k - iteration variables. i is generally used for looping over objects, but it can also be used for looping over timestep lengths. j is generally used
    ! for looping over pairs of objects, but it can also be used for individual objects when i is being used for timestep lengths. k is always used for looping over
    ! dimensions

    ! timestepNum - tracks the current timestep number, used for debugging and checking whether timesteps synchronise (allowing file outputs, timestep length increases and
    ! checking which timestep lengths need to be considered on each timestep). The first timestep has timestepNum=0

    ! maxPower - maximum power of 2 used for timestep multipliers. The multipliers range from 2^-maxPower to 2^maxPower
    ! nPossibleTImestepLengths - number of possible timestep lengths, equal to (2*maxPower)+1

    ! sync - number of timesteps of the shortest possible length per single longest-length timestep, used for checking whether file outputs are allowed on a given timestep,
    ! and factors of sync are also used to check whether a given timestep length should be considered on any given timestep

    ! encounters - 2D array storing true/false values depending on whether a given pair of objects is currently in a close encounter. Note that around half of this array
    ! is redundant as it is symmetrical. I am leaving it as an nxn array for ease of coding but the bottom left side of the array will always store false values as these
    ! pairs of objects would have already been checked when considering the other side of the array, so checking them again is redundant. The values on the
    ! bottom left - top right diagonal will also always be false as an object will not be in an encounter with itself

    ! occupied - a logical value indicating whether any objects are on the timestep length currently being considered
    ! twopi - 2*pi
    ! threehalves - 3/2
    ! reciplog2 - 1/log(2), where here log is the base 10 logarithm

    ! tLim - time limit for the simulation. The simulation should stop at the first fully synchronised timestep after the condition t>tLim is reached, unless the
    ! energy error becomes too large before that point

    ! tWrite - interval between file writes. File writes should occur at the first fully synchronised timestep after the condition tcount>tWrite is reached, after which
    ! tWrite is subtracted from tcount

    ! eta - accuracy parameter which scales the optimal timestep length for each object
    ! EerrLim - maximum allowed energy error
    ! desiredVirRat - desired virial ratio - may make this a parameter for this subroutine in the future
    ! closeThreshold - maximum distance between two objects for something to be considered a "close encounter"
    ! dtBase - base (unmultiplied) timestep length
    ! t - current simulation time
    ! tcount - time since previous file write (not exactly, as file writes are followed by tcount=tcount=-tWrite, rather than tcount=0._dp)
    ! dtMin - minimum possible timestep length, equal to dtBase * 2^-maxPower

    ! timestepMultipliers - timestep length multiplier for each object. This is needed despite essentially the same information being stored in doThisObject
    ! because the timestep subroutine only takes one row of doThisObject as this is how I initially coded it

    ! timeSinceLast - time since the last timestep on which each object had its position and velocity updated
    ! dtOpt - optimal timestep length for a given object. Not an array as it is no longer needed for a given object after it has been assigned an allowed timestep length

    ! trialdt - optimal allowed timestep length for a given object stored temporarily while checking if a move to this timestep length is permitted. I may combine dtOpt
    ! and trialdt into one variable in the future as there is no reason for them to be separate values (dtOpt is no longer needed after trialdt has been calculated), but
    ! this would require me to modify the timestep_length subroutine so I am leaving it as is for now

    ! m - mass of each object
    ! pos - position of each object at the start of its most recent timestep
    ! vel - velocity of each object at the start of its most recent timestep
    ! acc - acceleration of each object
    ! jrk - jerk of each object
    ! snp - snap of each object
    ! crk - crackle of each object
    ! endPos - position of each object at the end of its most recent timestep
    ! endVel - velocity of each object at the end of its most recent timestep
    ! comPos - center of mass
    ! comVel - center of velocity
    ! accPred - acceleration of each object at its predicted position and velocity at the end of its most recent timestep before snap and crackle are considered
    ! jrkPred - jerk of each object at its predicted position and velocity at the end of its most recent timestep before snap and crackle are considered
    ! origDists - distance of each object from the origin
    ! vmags - velocity magnitude of each object
    ! closest - ID (index in pos array) of the closest other object to each object, followed by the distance to this object
    ! ecc - eccentricity of a given binary system or parabolic encounter
    ! sma - semi-major axes of the components of a given binary system (set to zero for parabolic encounters so that they are obvious in the outputs)
    ! period - period of a given binary system (set to zero for parabolic encounters so that they are obvious in the output)
    ! dr - displacement vector between two positions. This could be the positions of two objects or the start- and end-of-timestep positions of a single object
    ! dv - difference between two velocity vectors. This could be the velocities of two objects or the start- and end-of-timestep velocities of a single object
    ! rcrossv - dr x dv for a given binary or encounter
    ! Ek - kinetic energy
    ! Ep - potential energy
    ! E0 - initial total energy
    ! E - total energy at a given time
    ! Eerr - energy error, which is the fractional difference between the current and initial total energies
    ! Ebin - energy of a given binary or encounter
    ! virRat - virial ratio
    ! mTot - total mass in the simulation
    ! mbin - total mass of a given binary or encounter
    ! Lbin2 - angular momentum squared for a given binary or encounter
    ! dist - distance between 2 objects
    ! dist2 - distance squared between 2 objects
    ! vmag2 - velocity magnitude squared
    ! amag2 - acceleration magnitude squared
    ! jmag2 - jerk magnitude squared
    ! smag2 - snap magnitude squared
    ! cmag2 - crackle magnitude squared

    ! closestDist - keeps track of the closest distance to a given object for all objects checked so far on a given timestep. This can probably be replaced with
    ! closest(2,i) to be honest, will think about making this change in the future

    ! exponent - the x in dt = dtBase * 2^x, used in filling the doThisObject array


    

    
    OPEN(7, file='xpositions.txt', status='replace')
    OPEN(8, file='ypositions.txt', status='replace')
    OPEN(9, file='zpositions.txt', status='replace')
    OPEN(10, file='xvelocities.txt', status='replace')
    OPEN(11, file='yvelocities.txt', status='replace')
    OPEN(12, file='zvelocities.txt', status='replace')
    OPEN(13, file='origin_dists.txt', status='replace')
    OPEN(14, file='velocity_magnitudes.txt', status='replace')
    OPEN(15, file='closest_objects.txt', status='replace')
    OPEN(16, file='energy_error.txt', status='replace')
    OPEN(17, file='binary_properties.txt', status='replace') ! Format is "object i, object j, eccentricity, semi-major axis i, semi-major axis j, period, time"
    
    ! Adjustable values (can be changed)
    tLim = 2.e1_dp / tunit
    tWrite = 1.e-1_dp / tunit
    eta = 1.e-6_dp
    EerrLim = 1.e-5_dp
    desiredVirRat = 1._dp
    closeThreshold = 1.e-1_dp
    dtBase = 1.e-7_dp ! Hardcoded for now, but I may make it able to change based on the initial conditions at some point. It should NOT change for a given simulation
                      ! while the simulation is running
    maxPower = 8

    ! Constants (do not change these)
    twopi = 8._dp * ATAN(1._dp)
    threehalves = 3._dp/2._dp
    nPossibleTimestepLengths = 1 + (2 * maxPower)
    sync = (2**maxPower)**2
    reciplog2 = 1._dp / LOG(2._dp)

    ! Setting up doThisObject
    ALLOCATE(doThisObject(1:n, 1:nPossibleTimestepLengths))
    doThisObject = .false.

    ! Setting up dtAllowedMultipliers and dtMin
    ALLOCATE(dtAllowedMultipliers(1:nPossibleTimestepLengths))
    DO i=1,nPossibleTimestepLengths
        dtAllowedMultipliers(i) = 2._dp ** (i - maxPower - 1) ! i-maxPower-1 converts to the correct exponent (i.e. for i=1 we get 2^-maxPower)
    END DO
    dtMin = dtBase * dtAllowedMultipliers(1)

    ! Set up initial conditions
    IF (initialConditions == 2) THEN
        CALL setup_fig_eight(pos, vel, m) ! n=3 is assumed
    ELSE
        CALL setup_plummer(n, pos, vel, m)
    END IF

    ! Scaling velocities to a desired virial ratio
    ! This should NOT be done for the figure-of-eight test
    IF (initialConditions /= 2) THEN

        ! Need to know the total kinetic and potential energies for this
        Ek = 0._dp
        Ep = 0._dp
        DO i=1,n
            vmag2 = 0._dp ! Reset to zero for each i
            DO k=1,ndims
                vmag2 = vmag2 + (vel(k,i)**2)
            END DO
            Ek = Ek + (0.5_dp * m(i) * vmag2)
        END DO

        DO i=1,n-1
            DO j=i+1,n ! These boundaries avoid double-counting pairs of objects
                dist2 = 0._dp ! Reset to zero for each ij pair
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

    comPos(:) = comPos(:) / mTot
    comVel(:) = comVel(:) / mTot

    DO i=1,n
        pos(:,i) = pos(:,i) - comPos(:)
        vel(:,i) = vel(:,i) - comVel(:)
    END DO

    ! Initial total energy
    ! Some of this (the potential energy) is recalculating something that has already been calculated if the initial conditions are not the figure-of-eight test
    ! The kinetic energy has also been partially calculated in those cases, but if reused it would need to be scaled as the velocities will have all been scaled
    ! It is fine to recalculate these values fully as it doesn't take too much time and is easier to code this way
    Ek = 0._dp
    Ep = 0._dp
    encounters = .false. ! This is assumed to be the case at the start
    DO i=1,n
        vmag2 = 0._dp
        DO k=1,ndims
            vmag2 = vmag2 + (vel(k,i)**2)
        END DO
        Ek = Ek + (0.5_dp * m(i) * vmag2)
    END DO

    DO i=1,n-1
        DO j=i+1,n
            dist2 = 0._dp
            DO k=1,ndims
                dist2 = dist2 + ((pos(k,i) - pos(k,j))**2)
            END DO
            dist = SQRT(dist2) ! Might as well do this as otherwise SQRT(dist2) would keep being called
            Ep = Ep - ((m(i) * m(j)) / dist)

            ! Checking for a close encounter - fits nicely into the potential energy calculation as it would also ideally avoid double-counting pairs
            IF (dist <= closeThreshold) THEN
                encounters(i,j) = .true.
            END IF
        END DO
    END DO

    E0 = Ek + Ep

    ! Distances from origin and velocity magnitudes at t=0
    DO i=1,n
        dist2 = 0._dp
        vmag2 = 0._dp
        DO k=1,ndims
            dist2 = dist2 + (pos(k,i)**2)
            vmag2 = vmag2 + (vel(k,i)**2)
        END DO
        origDists(i) = SQRT(dist2)
        vmags(i) = SQRT(vmag2)
    END DO

    ! Closest object to each other object at t=0
    DO i=1,n
        closestDist = 1.e20_dp ! Arbitrarily large number
        DO j=1,n ! Needs to be done for all ij pairs (including duplicates) as objects may not be mutually closest to each other
            IF (i==j) CYCLE ! Avoids an object being its own closest other object
            dist2 = 0._dp
            DO k=1,ndims
                dist2 = dist2 + ((pos(k,i) - pos(k,j))**2)
            END DO
            dist = SQRT(dist2)
            IF (dist<closestDist) THEN
                closest(1,i) = j ! Index of the current closest object to object i
                closest(2,i) = dist
                closestDist = dist ! The closest distance to object i should now be dist
            END IF
        END DO
    END DO

    ! Checking for binaries and generating some file outputs if the binary is bound
    DO i=1,n-1
        DO j=i+1,n
            IF (encounters(i,j)) THEN
                Ebin = 0._dp
                mbin = m(i) + m(j)

                ! Contribution to binary energy by KE of object i
                vmag2 = 0._dp
                DO k=1,ndims
                    vmag2 = vmag2 + (vel(k,i)**2)
                END DO
                Ebin = Ebin + (0.5_dp * m(i) * vmag2)

                ! Contribution to binary energy by KE of object j
                vmag2 = 0._dp
                DO k=1,ndims
                    vmag2 = vmag2 + (vel(k,j)**2)
                END DO
                Ebin = Ebin + (0.5_dp * m(j) * vmag2)

                ! Contribution to binary energy by PE
                dist2 = 0._dp
                dr(:) = pos(:,i) - pos(:,j) ! Needed later so might as well calculate the potential energy using this
                DO k=1,ndims
                    dist2 = dist2 + (dr(k)**2)
                END DO
                Ebin = Ebin - ((m(i) * m(j)) / SQRT(dist2))

                IF (Ebin <= 0._dp) THEN
                    ! Either a parabolic encounter (Ebin=0) or is a bound binary (Ebin<0)

                    dv(:) = vel(:,i) - vel(:,j) ! Note that dr has already been calculated

                    rcrossv(1) = (dr(2) * dv(3)) - (dr(3) * dv(2))
                    rcrossv(2) = (dr(3) * dv(1)) - (dr(1) * dv(3))
                    rcrossv(3) = (dr(1) * dv(2)) - (dr(2) * dv(1))

                    Lbin2 = 0._dp
                    DO k=1,ndims
                        Lbin2 = Lbin2 + (((m(i) * m(j) * rcrossv(k)) / mbin)**2)
                    END DO
                    ecc = SQRT(1._dp + ((2._dp * mbin * Lbin2 * Ebin) / (((m(i) * m(j))**3))))
                    IF (Ebin == 0._dp) THEN
                        ! Setting other orbital parameters to zero to make them obvious in the output files
                        sma(1) = 0._dp
                        sma(2) = 0._dp
                        period = 0._dp
                    ELSE
                        sma(1) = -1._dp * ((m(i) * (m(j)**2)) / (2._dp * mbin * Ebin))
                        sma(2) = -1._dp * (((m(i)**2) * m(j)) / (2._dp * mbin * Ebin))
                        period = (twopi / SQRT(mbin)) * ((-1._dp * ((m(i) * m(j)) / (2._dp * Ebin)))**threehalves)
                    END IF

                    WRITE(17,*) i, j, ecc, sma(1), sma(2), period*tunit, t*tunit
                END IF
            END IF
        END DO
    END DO

    ! t, tcount and timestepNum need to be zero at the start of the simulation
    t = 0._dp
    tcount = 0._dp
    timestepNum = 0

    ! Initially all objects will be on the shortest possible timestep length
    timestepMultipliers = 2._dp ** (-1._dp * maxPower)

    ! Writing initial conditions to files
    WRITE(7,*) pos(1,:)
    WRITE(8,*) pos(2,:)
    WRITE(9,*) pos(3,:)
    WRITE(10,*) vel(1,:)
    WRITE(11,*) vel(2,:)
    WRITE(12,*) vel(3,:)
    WRITE(13,*) origDists(:)
    WRITE(14,*) vmags(:)*vunit
    WRITE(15,*) closest(:,:) ! Entries 1, 3, 5, etc in each line are the IDs of the nearest objects. Entries 2, 4, 6, etc are the distances to those objects
    WRITE(16,*) Eerr, t*tunit ! Note these will both be zero (or something like 10^-308) here. They are included for consistency in the number of lines in this set of
                              ! output files


    ! This is assumed to be the case at the start of the first timestep
    endPos(:,:) = pos(:,:)
    endVel(:,:) = vel(:,:)

    ! Main loop
    ! Each run through the loop is one timestep of the shortest possible length
    DO

        ! Filling up doThisObject
        doThisObject = .false. ! Needs to be done each time so that objects don't end up in multiple rows of doThisObject simultaneously
        DO i=1,n
            exponent = LOG(timestepMultipliers(i)) * reciplog2 ! Base 2 logarithm of timestepMultipliers(i)
            doThisObject(i,(INT(exponent) + maxPower + 1)) = .true. ! exponent should be x.0000000, so converting to an integer should be fine
                                                                    ! Adding maxPower + 1 means that the minimum possible timestep length has a second index of 1
                                                                    ! in the doThisObject array
        END DO

        DO i=1,nPossibleTimestepLengths
            IF (MODULO(timestepNum, (sync / (2**(i-1)))) == 0) THEN
                ! The above condition means that a longer timestep of a given length synchronises with the shortest possible timestep length on this timestep.
                ! Objects with the given longer timestep length will have their positions and velocities updated.
                ! Note that the case where i=numPossibleTimestepLengths corresponds to the shortest possible timestep length, and so the condition in the above
                ! IF statement will always be true
                occupied = .false. ! By default, assume that there is not an object on this timestep length. If an object IS on this timestep length, then occupied
                                   ! will be set to true and the timestep subroutine will be called. Occupied can either be reset to false within this IF statement
                                   ! or outside of it. Setting it to false within the IF statement probably marginally speeds up the code (would not be a significant
                                   ! speed increase though as it will just be cutting out making changes to a single variable a few times every timestep)
                DO j=1,n 
                    IF (doThisObject(j,(nPossibleTimestepLengths + 1 - i))) THEN
                        ! numPossibleTimestepLengths + 1 - i means that for i=1, doThisObject(j,nPossibleTimestepLengths), which corresponds to the longest possible 
                        ! timestep length, will be considered

                        ! endPos and endVel are the arrays that are actually updated by the timestep subroutine. The start-of-timestep values (which will be the values
                        ! stored in endPos and endVel before they are updated - as the unupdated values are those from the end of the previous timestep)
                        ! are needed for interpolation of positions and velocities when considering other objects
                        ! The values in endPos(:,j) and endVel(:,j) before updating are not needed when updating the positions and velocities of object j
                        pos(:,j) = endPos(:,j)
                        vel(:,j) = endVel(:,j)

                        timeSinceLast(j) = 0._dp ! Setting this to zero here as the value in timeSinceLast(j) is not needed when object j is having its
                                                 ! position and velocity updated by the timestep subroutine. Setting to zero here therefore avoids having a
                                                 ! separate DO loop after calling the timestep subroutine to reset timeSinceLast to zero for the objects that were updated

                        occupied = .true. ! There IS an object on this timestep length, so the timestep subroutine should be called
                    END IF
                END DO

                IF (occupied) THEN ! If there are no objects on this timestep length, there is no point calling the timestep subroutine
                    CALL timestep(n, ndims, m, pos, vel, acc, jrk, snp, crk, endPos, endVel, accPred, jrkPred, &
                    (dtBase * dtAllowedMultipliers(nPossibleTimestepLengths + 1 - i)), dtBase, doThisObject(:,(nPossibleTimestepLengths + 1 -i)), timestepMultipliers, &
                    timeSinceLast)
                END IF
            END IF
        END DO

        ! Updating timeSinceLast for all objects that aren't on the shortest possible timestep length
        DO i=1,n
            IF (doThisObject(i,1) .eqv. .false.) THEN
                timeSinceLast(i) = timeSinceLast(i) + dtMin
            END IF
        END DO

        ! Updating timestep lengths
        ! NOTE: Objects can only move to a longer timestep in cases where the timestep length they are moving to synchronises with the one they are currently on
        ! at the start of the next timestep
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
            dtOpt = eta * (SQRT(amag2 * smag2) + jmag2)
            dtOpt = dtOpt / (SQRT(jmag2 * cmag2) + smag2)
            dtOpt = SQRT(dtOpt)
            CALL timestep_length(nPossibleTimestepLengths, dtBase, dtAllowedMultipliers, dtOpt, trialdt)

            IF (trialdt < timestepMultipliers(i)) THEN
                ! Timestep length changes can only occur when the current and target timestep lengths have timesteps that start at the beginning of the next timestep
                ! Due to the consistent ratio between each timestep length, if a given timestep length has a timestep that starts at a given point, all shorter timestep
                ! lengths will also have a timestep that starts at that same point. This means that as long as the current timestep length synchronises with the shortest
                ! possible timestep length, then a move to a shorter timestep length is allowed as the target timestep length will also synchronise
                ! The synchronisation check needs to be slightly different when moving to a longer timestep (see the ELSE IF part of this IF statement)

                IF (MODULO((timestepNum+1), INT(timestepMultipliers(i) * (2**maxPower))) == 0) THEN
                    ! The above condition checks whether the current timestep length and the shortest possible timestep length synchronise at the start
                    ! of the next timestep (hence the timestepNum+1). The number of shortest possible timestep lengths per current timestep length is just
                    ! the ratio between their multipliers, which is timestepMultipliers(i)/2^-maxPower, which is equivalent to timestepMultipliers(i) * 2^maxPower.
                    ! The value of timestepMultipliers(i) * 2^maxPower is always an integer by definition, but will not be stored as an integer and so the conversion
                    ! is included in the IF statement condition

                    timestepMultipliers(i) = trialdt
                END IF

            ELSE IF (trialdt > timestepMultipliers(i)) THEN
                ! Not using an ELSE statement because I don't the following to happen if trialdt==timestepMultipliers(i). When that is the case, no change will be made
                ! to timestepMultipliers(i) regardless

                ! When moving to a longer timestep length, the target timestep length will not necessarily synchronise with the current timestep length whenever the
                ! current timestep length synchronises with the shortest possible timestep length. However, the current and target timestep lengths will always
                ! synchronise whenever the target timestep length synchronises with the shortest possible timestep length, so instead the code checks for synchronisation
                ! in this way instead

                IF (MODULO((timestepNum+1), INT((trialdt * (2**maxPower)))) == 0) THEN
                    ! This is similar to the check made in the case where trialdt < timestepMultipliers(i), but with the target timestep length used instead of the
                    ! current timestep length

                    timestepMultipliers(i) = trialdt
                END IF
            END IF
        END DO

        t = t + dtMin ! dtMin is the minimum timestep length. Increasing t by dtMin each time the main DO loop is run through is correct because
                      ! one run of the main DO loop corresponds to one minimum-length timestep. Longer timesteps will occur on some but not all runs of the main DO loop
        tcount = tcount + dtMin


        ! File outputs should only be done when all timestep lengths are synchronised at the start of the next timestep of shortest possible length
        IF (MODULO((timestepNum + 1), sync) == 0) THEN

            ! Total energy
            Ek = 0._dp
            Ep = 0._dp
            encounters = .false. ! I'm not necessarily checking for the length of any given encounter right now, so I can just set everything in the encounters array
                                 ! to false each time encounters are about to be checked for
            DO i=1,n 
                vmag2 = 0._dp
                DO k=1,ndims
                    vmag2 = vmag2 + (endVel(k,i)**2)
                END DO
                Ek = Ek + (0.5_dp * m(i) * vmag2)
            END DO

            DO i=1,n-1
                DO j=i+1,n 
                    dist2 = 0._dp
                    DO k=1,ndims
                        dist2 = dist2 + ((endPos(k,i) - endPos(k,j))**2)
                    END DO
                    dist = SQRT(dist2)
                    Ep = Ep - ((m(i) * m(j)) / dist)

                    ! Checking for a close encounter
                    IF (dist <= closeThreshold) THEN
                        encounters(i,j) = .true.
                    END IF

                END DO
            END DO

            E = Ek + Ep
            Eerr = ABS((E-E0)/E0)

            ! Checking for binaries and generating some file outputs if the binary is bound or if it is a parabolic encounter
            DO i=1,n-1
                DO j=i+1,n 
                    IF (encounters(i,j)) THEN
                        Ebin = 0._dp
                        mbin = m(i) + m(j)

                        ! Contribution to binary energy by KE of object i
                        vmag2 = 0._dp
                        DO k=1,ndims
                            vmag2 = vmag2 + (endVel(k,i)**2)
                        END DO
                        Ebin = Ebin + (0.5_dp * m(i) * vmag2)

                        ! Contribution to binary energy by KE of object j
                        vmag2 = 0._dp
                        DO k=1,ndims
                            vmag2 = vmag2 + (endVel(k,j)**2)
                        END DO
                        Ebin = Ebin + (0.5_dp * m(j) * vmag2)

                        ! Contribution to binary energy by PE
                        dist2 = 0._dp
                        dr(:) = endPos(:,i) - endPos(:,j) ! Needed later so might as well calculate the potential energy using this
                        DO k=1,ndims
                            dist2 = dist2 + (dr(k)**2)
                        END DO
                        Ebin = Ebin - ((m(i) * m(j)) / SQRT(dist2))

                        IF (Ebin <= 0._dp) THEN
                            ! System is either a parabolic encounter (E=0) or a bound binary (E<0)
                            dv(:) = endVel(:,i) - endVel(:,j) ! Note that dr has already been calculated

                            rcrossv(1) = (dr(2) * dv(3)) - (dr(3) * dv(2))
                            rcrossv(2) = (dr(3) * dv(1)) - (dr(1) * dv(3))
                            rcrossv(3) = (dr(1) * dv(2)) - (dr(2) * dv(1))

                            Lbin2 = 0._dp
                            DO k=1,ndims
                                Lbin2 = Lbin2 + (((m(i) * m(j) * rcrossv(k)) / mbin)**2)
                            END DO
                            ecc = SQRT(1._dp + ((2._dp * mbin * Lbin2 * Ebin) / (((m(i) * m(j))**3))))
                            IF (Ebin == 0._dp) THEN
                                ! Setting other orbital parameters to zero to make them obvious in the output files
                                sma(1) = 0._dp
                                sma(2) = 0._dp
                                period = 0._dp
                            ELSE
                                sma(1) = -1._dp * ((m(i) * (m(j)**2)) / (2._dp * mbin * Ebin))
                                sma(2) = -1._dp * (((m(i)**2) * m(j)) / (2._dp * mbin * Ebin))
                                period = (twopi / SQRT(mbin)) * ((-1._dp * ((m(i) * m(j)) / (2._dp * Ebin)))**threehalves)
                            END IF

                            WRITE(17,*) i, j, ecc, sma(1), sma(2), period*tunit, t*tunit
                        END IF
                    END IF
                END DO
            END DO

            ! Other file writes
            IF (Eerr >= EerrLim) THEN ! Stop the code if the energy error is too large. This takes priority over the regular file write conditions that depend on either
                                      ! the simulated time elapsed since the beginning of the simulation (file write if t>=tlim, then end the simulation) or on the 
                                      ! file write interval being reached (file write if tcount>=tWrite, then subtract tWrite from tcount)

                DO i=1,n 
                    ! Distances from origin and velocity magnitudes
                    dist2 = 0._dp
                    vmag2 = 0._dp
                    DO k=1,ndims
                        dist2 = dist2 + (endPos(k,i)**2)
                        vmag2 = vmag2 + (endVel(k,i)**2)
                    END DO
                    origDists(i) = SQRT(dist2)
                    vmags(i) = SQRT(vmag2)
                END DO

                DO i=1,n 
                    ! Finding the closest other object to each object
                    closestDist = 1.e20_dp ! Arbitrarily large number
                    DO j=1,n 
                        IF (i==j) CYCLE ! Avoids having the closest object to a given object be itself
                        dist2 = 0._dp
                        DO k=1,ndims
                            dist2 = dist2 + ((endPos(k,i) - endPos(k,j))**2)
                        END DO
                        dist = SQRT(dist2)
                        IF (dist < closestDist) THEN
                            closest(1,i) = j ! Index of the current closest object to object i
                            closest(2,i) = dist
                            closestDist = dist ! The closest distance to object i should now be dist
                        END IF
                    END DO
                END DO

                WRITE(7,*) endPos(1,:)
                WRITE(8,*) endPos(2,:)
                WRITE(9,*) endPos(3,:)
                WRITE(10,*) endVel(1,:)*vunit
                WRITE(11,*) endVel(2,:)*vunit
                WRITE(12,*) endVel(3,:)*vunit
                WRITE(13,*) origDists(:)
                WRITE(14,*) vmags(:)*vunit
                WRITE(15,*) closest(:,:) ! Entries 1, 3, 5, etc in each line are the IDs of the nearest objects. Entries 2, 4, 6, etc are the distances to those objects
                WRITE(16,*) Eerr, t*tunit
                EXIT
            END IF

            IF (t >= tLim) THEN ! This takes priority over the condition (tcount >= tWrite) in the event that both are satisfied
                DO i=1,n 
                    ! Distances from origin and velocity magnitudes
                    dist2 = 0._dp
                    vmag2 = 0._dp
                    DO k=1,ndims
                        dist2 = dist2 + (endPos(k,i)**2)
                        vmag2 = vmag2 + (endVel(k,i)**2)
                    END DO
                    origDists(i) = SQRT(dist2)
                    vmags(i) = SQRT(vmag2)
                END DO

                DO i=1,n 
                    ! Finding the closest other object to each object
                    closestDist = 1.e20_dp ! Arbitrarily large number
                    DO j=1,n 
                        IF (i==j) CYCLE ! Avoids having the closest object to a given object be itself
                        dist2 = 0._dp
                        DO k=1,ndims
                            dist2 = dist2 + ((endPos(k,i) - endPos(k,j))**2)
                        END DO
                        dist = SQRT(dist2)
                        IF (dist < closestDist) THEN
                            closest(1,i) = j ! Index of the current closest object to object i
                            closest(2,i) = dist
                            closestDist = dist ! The closest distance to object i should now be dist
                        END IF
                    END DO
                END DO

                WRITE(7,*) endPos(1,:)
                WRITE(8,*) endPos(2,:)
                WRITE(9,*) endPos(3,:)
                WRITE(10,*) endVel(1,:)*vunit
                WRITE(11,*) endVel(2,:)*vunit
                WRITE(12,*) endVel(3,:)*vunit
                WRITE(13,*) origDists(:)
                WRITE(14,*) vmags(:)*vunit
                WRITE(15,*) closest(:,:) ! Entries 1, 3, 5, etc in each line are the IDs of the nearest objects. Entries 2, 4, 6, etc are the distances to those objects
                WRITE(16,*) Eerr, t*tunit
                EXIT

            ELSE IF (tcount >= tWrite) THEN

                DO i=1,n 
                    ! Distances from origin and velocity magnitudes
                    dist2 = 0._dp
                    vmag2 = 0._dp
                    DO k=1,ndims
                        dist2 = dist2 + (endPos(k,i)**2)
                        vmag2 = vmag2 + (endVel(k,i)**2)
                    END DO
                    origDists(i) = SQRT(dist2)
                    vmags(i) = SQRT(vmag2)
                END DO

                DO i=1,n 
                    ! Finding the closest other object to each object
                    closestDist = 1.e20_dp ! Arbitrarily large number
                    DO j=1,n 
                        IF (i==j) CYCLE ! Avoids having the closest object to a given object be itself
                        dist2 = 0._dp
                        DO k=1,ndims
                            dist2 = dist2 + ((endPos(k,i) - endPos(k,j))**2)
                        END DO
                        dist = SQRT(dist2)
                        IF (dist < closestDist) THEN
                            closest(1,i) = j ! Index of the current closest object to object i
                            closest(2,i) = dist
                            closestDist = dist ! The closest distance to object i should now be dist
                        END IF
                    END DO
                END DO

                WRITE(6,*) Eerr, t*tunit
                WRITE(7,*) endPos(1,:)
                WRITE(8,*) endPos(2,:)
                WRITE(9,*) endPos(3,:)
                WRITE(10,*) endVel(1,:)*vunit
                WRITE(11,*) endVel(2,:)*vunit
                WRITE(12,*) endVel(3,:)*vunit
                WRITE(13,*) origDists(:)
                WRITE(14,*) vmags(:)*vunit
                WRITE(15,*) closest(:,:) ! Entries 1, 3, 5, etc in each line are the IDs of the nearest objects. Entries 2, 4, 6, etc are the distances to those objects
                WRITE(16,*) Eerr, t*tunit
                tcount = tcount - tWrite ! Not just resetting tcount to zero because this could cause the file outputs to drift from the intended times over the course
                                         ! of the simulation. Subtracting twrite keeps the file outputs at times as close to multiples of twrite as possible
            END IF
        END IF

        timestepNum = timestepNum + 1
    END DO
   
    RETURN
    
END SUBROUTINE n_body_simulation

! Subroutine that performs a single timestep of a given length for some or all of the objects
SUBROUTINE timestep(n, ndims, m, pos, vel, acc, jrk, snp, crk, endPos, endVel, accPred, jrkPred, dt, dtBase, doThisObject, timestepMultipliers, timeSinceLast)
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    INTEGER, INTENT(IN) :: n, ndims
    LOGICAL, INTENT(IN) :: doThisObject(1:n) ! This is just one row of the doThisObject array that is defined in the n_body_simulation subroutine
    REAL(dp), INTENT(IN) :: m(1:n), pos(1:ndims, 1:n), vel(1:ndims, 1:n), dt, dtBase, timestepMultipliers(1:n), timeSinceLast(1:n)
    REAL(dp), INTENT(INOUT) :: endPos(1:ndims, 1:n), endVel(1:ndims, 1:n), acc(1:ndims, 1:n), jrk(1:ndims, 1:n), snp(1:ndims, 1:n), crk(1:ndims, 1:n)
    REAL(dp), INTENT(INOUT) :: accPred(1:ndims, 1:n), jrkPred(1:ndims, 1:n)
    INTEGER :: i, j, k
    REAL(dp) :: dt2, dt3, dt4, dt5, recipdt2, recipdt3, recip6, recip24, recip120, dtFrac, vdotr, dist, dist2, dist3, dist5, dr(1:ndims), dv(1:ndims)
    REAL(dp) :: interPos(1:ndims, 1:n), interVel(1:ndims, 1:n)

    dt2 = dt**2
    dt3 = dt**3
    dt4 = dt**4
    dt5 = dt**5
    recipdt2 = 1._dp/dt2
    recipdt3 = 1._dp/dt3
    recip6 = 1._dp/6._dp
    recip24 = 1._dp/24._dp
    recip120 = 1._dp/120._dp

    DO i=1,n 
        ! Interpolation of positions and velocities - needs to be done BEFORE the rest of the subroutine (other than setting the values of constants)
        ! First order approximation - assuming constant velocity throughout a long timestep when interpolating positions, and assuming constant acceleration when
        ! interpolating velocities. Neither of these are true in reality
        IF (doThisObject(i)) THEN
            ! These objects don't need their positions or velocities interpolated. Their values for interPos and interVel are set to pos and vel so that
            ! interPos and interVel can be used for all objects in later calculations
            interPos(:,i) = pos(:,i)
            interVel(:,i) = vel(:,i)
        ELSE
            IF ((dtBase * timestepMultipliers(i)) < dt) THEN
                ! Short-timestep objects - no need to interpolate anything as the current timestep does not begin during one of their timesteps
                ! Just set interPos and interVel to endPos and endVel respectively. Due to the timestep lengths being handled in descending order, these objects will 
                ! not have had their positions updated yet so pos and vel will not have been set to the correct values for the start of the current timestep.
                ! Instead, endPos and endVel will contain the positions and velocities at the start of the current timestep (as they store the values for the end 
                ! of the previous timestep for that object)
                ! Since endPos and endVel are set to be equal to pos and vel at the start of the first timestep, this IF statement also works as intended
                ! for the first timestep
                interPos(:,i) = endPos(:,i)
                interVel(:,i) = endVel(:,i)
            ELSE
                ! Long-timestep objects, need to interpolate. In this case pos and vel store the positions and velocities of the relevant objects at the start
                ! of the previous timestep on which they were updated, while endPos and endVel store the values at the end of that timestep
                ! If a given long-timestep object also has its position and velocity updated on this specific timestep, it will have already been updated due to the
                ! timestep lengths being handled in descending order. This means that pos, vel, endPos and endVel store the start-of-timestep positions and velocities
                ! and end-of-timestep positions and velocities respectively. However, timeSinceLast(i) will be 0._dp in these specific cases, so interPos and interVel
                ! will be equal to pos and vel (which they should be for the case mentioned)
                dtFrac = timeSinceLast(i) / (dtBase * timestepMultipliers(i))
                dr(:) = endPos(:,i) - pos(:,i) ! Here dr and dv are the end-of-timestep values minus the start-of-timestep values, rather than the difference between
                                               ! the values for a pair of objects
                dv(:) = endVel(:,i) - vel(:,i)
                interPos(:,i) = pos(:,i) + (dr(:) * dtFrac)
                interVel(:,i) = vel(:,i) + (dv(:) * dtFrac)
            END IF
        END IF
    END DO

    DO i=1,n
        IF (doThisObject(i)) THEN ! Only calculate new derivatives of the motion for certain objects
            acc(:,i) = 0._dp
            jrk(:,i) = 0._dp

            DO j=1,n 
                IF (i==j) CYCLE ! Object i does not contribute to the gravity it experiences
                dist2 = 0._dp
                vdotr = 0._dp
                dr(:) = interPos(:,i) - interPos(:,j)
                dv(:) = interVel(:,i) - interVel(:,j)
                DO k=1,ndims
                    vdotr = vdotr + (dv(k) * dr(k))
                    dist2 = dist2 + (dr(k)**2)
                END DO
                dist = SQRT(dist2)
                dist3 = dist**3
                dist5 = dist**5
                acc(:,i) = acc(:,i) - ((m(j) * dr(:)) / dist3)
                jrk(:,i) = jrk(:,i) + (m(j) * ((dv(:) / dist3) - ((3._dp * vdotr * dr(:)) / dist5)))
            END DO
        END IF
    END DO

    ! Predicted end-of-timestep positions and velocities (before snap and crackle are accounted for)
    ! Note that the predicted positions and velocities do NOT need to be in separate arrays to the pre-timestep positions and celocities, as the
    ! pre-timestep positions and velocities are not needed for the remainder of the timestep after the predicted positions and velocities have been calculated
    DO i=1,n 
        IF (doThisObject(i)) THEN
            interPos(:,i) = interPos(:,i) + (interVel(:,i) * dt) + (0.5_dp * acc(:,i) * dt2) + (recip6 * jrk(:,i) * dt3)
            interVel(:,i) = interVel(:,i) + (acc(:,i) * dt) + (0.5_dp * jrk(:,i) * dt2) ! Velocity MUST be updated AFTER position, as updating the position requires
                                                                                        ! the start-of-timestep velocity
        END IF
    END DO

    ! Predicted accelerations and jerks at the predicted positions and velocities
    ! Note that the positions and velocities of other objects are NOT reinterpolated despite the fact that interPos and interVel now contain end-of-timestep
    ! positions and velocities for some objects
    DO i=1,n 
        IF (doThisObject(i)) THEN
            accPred(:,i) = 0._dp
            jrkPred(:,i) = 0._dp

            DO j=1,n 
                IF (i==j) CYCLE
                dist2 = 0._dp
                vdotr = 0._dp
                dr(:) = interPos(:,i) - interPos(:,j)
                dv(:) = interVel(:,i) - interVel(:,j)
                DO k=1,ndims
                    vdotr = vdotr + (dv(k) * dr(k))
                    dist2 = dist2 + (dr(k)**2)
                END DO
                dist = SQRT(dist2)
                dist3 = dist**3
                dist5 = dist**5
                accPred(:,i) = accPred(:,i) - ((m(j) * dr(:)) / dist3)
                jrkPred(:,i) = jrkPred(:,i) + (m(j) * ((dv(:) / dist3) - ((3._dp * vdotr * dr(:)) / dist5)))
            END DO
        END IF
    END DO

    ! Snaps and crackles
    ! For objects other than the ones that are being updated on this timestep, accPred and jrkPred will contain accelerations and jerks at predicted positions and
    ! velocities at the end of their most recent timestep. No idea if this is correct (or if I need to use different values of dt for them maybe), will ask Simon
    ! when I next meet with him
    DO i=1,n 
        IF (doThisObject(i)) THEN
            snp(:,i) = 0._dp
            crk(:,i) = 0._dp

            DO j=1,n 
                IF (i==j) CYCLE
                snp(:,i) = snp(:,i) - (recipdt2 * ((6._dp * (acc(:,j) - accPred(:,j))) + (dt * ((4._dp * jrk(:,j)) + (2._dp * jrkPred(:,j))))))
                crk(:,i) = crk(:,i) + (recipdt3 * ((12._dp * (acc(:,j) - accPred(:,j))) + (6._dp * dt * (jrk(:,j) + jrkPred(:,j)))))
            END DO
        END IF
    END DO

    ! Position and velocity corrections. This COULD be included in the previous DO loop after cycling through all j's for a given i as the snap/crackle
    ! calculations in the actual loop do not involve the predicted positions/velocities of the relevant objects (the contributions of the predicted
    ! positions/velocities are contained within accPred and jrkPred, which were calculated beforehand). Updating the positions and velocities during the same DO loop
    ! as the snaps and crackles are esimated shouldn't affect the snap and crackle estimations, and won't have any effect on the calculated positions and velocities
    ! as long as they are updated AFTER cycling through all j's for a given i. I have decided against putting them in the same DO loop
    ! in order to make the code easier to follow
    DO i=1,n
        IF (doThisObject(i)) THEN
            interPos(:,i) = interPos(:,i) + (recip24 * snp(:,i) * dt4) + (recip120 * crk(:,i) * dt5)
            interVel(:,i) = interVel(:,i) + (recip6 * snp(:,i) * dt3) + (recip24 * crk(:,i) * dt4)

            ! Also setting endPos and endVel to be equal to interPos and interVel respectively for the objects that are having their positions and velocities
            ! updated on this specific timestep. This allows both the start- and end-of-timestep positions and velocities to be stored for interpolation purposes
            endPos(:,i) = interPos(:,i)
            endVel(:,i) = interVel(:,i)
        END IF
    END DO

    RETURN

END SUBROUTINE timestep

! Converts an arbitrary timestep length in to one of the allowed timestep length multipliers
SUBROUTINE timestep_length(nPossibleTimestepLengths, dtBase, dtAllowedMultipliers, dtOpt, timestepMultiplier)
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    INTEGER, INTENT(IN) :: nPossibleTimestepLengths
    REAL(dp), INTENT(IN) :: dtBase, dtOpt, dtAllowedMultipliers(1:nPossibleTimestepLengths)
    REAL(dp), INTENT(OUT) :: timestepMultiplier ! NOT timestepMultipliers, as this is a single entry in that array rather than the entire array
    INTEGER :: i 
    REAL(dp) :: dtRatio

    dtRatio = dtOpt/dtBase

    IF (dtRatio < dtAllowedMultipliers(1)) THEN
        ! Ideal timestep length is shorter than the shortest allowed timestep length, so just give this object the shortest allowed timestep length
        timestepMultiplier = dtAllowedMultipliers(1)
    ELSE IF (dtRatio > dtAllowedMultipliers(nPossibleTimestepLengths)) THEN
        ! Ideal timestep length is longer than the longest allowed timestep length, so just give this object the longest allowed timestep length
        timestepMultiplier = dtAllowedMultipliers(nPossibleTimestepLengths)
    ELSE
        ! The following assumes that dtAllowedMultipliers is sorted in ascending order (which it should be)
        DO i=2,nPossibleTimestepLengths ! Start from i=2 because the case for i=1 has already been checked earlier in the IF statement
            IF (dtRatio < dtAllowedMultipliers(i)) THEN
                ! dtRatio is between dtAllowedMultipliers(i-1) and dtAllowedMultipliers(i), so use dtAllowedMultipliers(i-1) as the timestep length multiplier
                timestepMultiplier = dtAllowedMultipliers(i-1)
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