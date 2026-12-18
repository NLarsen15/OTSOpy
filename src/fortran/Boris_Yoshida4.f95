! ************************************************************************************************************************************
! subroutine BorisYoshida4:
! 4th order, volume-preserving, time-reversible particle pusher Yoshida (1990) / Forest-Ruth (1990)
!
! INPUT:
! Variables used from the particle module
!
! OUTPUT:
! Xnew - New position of CR [GSM or GEO coordinates]
! Vnew - New velocity of CR [m/s]
! XnewGDZ - New position of CR [GDZ coordinates]
!
! ************************************************************************************************************************************
subroutine BorisYoshida4(VelocityArray, PositionArray, &
    h, BetaError, FinalStep, M, Q, secondTotal, &
    mindistcheck, DistanceTraveled, steps, TimeElapsed, counter, &
    OLDPositionArray, OLDVelocityArray, &
    OLDsecondTotal, MDP, MaxGyroPercent, R, firsth, &
    CachedBfield, CachedBfieldValid)

USE SharedParameters
implicit none

real(8), intent(inout) :: VelocityArray(2,3)
real(8), intent(inout) :: PositionArray(3,3)

real(8), intent(inout) :: h
real(8), intent(inout) :: secondTotal

logical, intent(inout) :: mindistcheck

real(8), intent(inout) :: DistanceTraveled
real(8), intent(inout) :: TimeElapsed

integer(8), intent(inout) :: steps
integer, intent(inout) :: counter

real(8), intent(in) :: BetaError
real(8), intent(in) :: M, Q

logical, intent(in) :: FinalStep

real(8), intent(inout) :: OLDPositionArray(3,3)
real(8), intent(inout) :: OLDVelocityArray(2,3)

real(8), intent(inout) :: OLDsecondTotal

real(8), intent(inout) :: MDP(3)

real(8), intent(in) :: MaxGyroPercent
real(8), intent(in) :: R
real(8), intent(in) :: firsth

real(8), intent(inout) :: CachedBfield(3)
logical, intent(inout) :: CachedBfieldValid

! Yoshida / Forest-Ruth triple-jump coefficients
real(8), parameter :: CBRT2 = 1.2599210498948731647672106d0       ! 2**(1/3)
real(8), parameter :: W1 = 1.0d0 / (2.0d0 - CBRT2)                 !  1.3512071919596578
real(8), parameter :: W0 = -CBRT2 / (2.0d0 - CBRT2)                ! -1.7024143839193153

! Sub-step k samples the field at time t + C(k) h; C(1) - C(3) = W1 - 1
real(8), parameter :: SampleSpan = W1 - 1.0d0

real(8), parameter :: FieldVarLimit = 0.50d0   ! reject the step if B changes by more than 50% across it (safety net)

real(8) :: Tau(3)
real(8) :: Bsub(3,3)

real(8) :: x0(3), x0_Re(3), v0(3)
real(8) :: x(3), v(3), Vrot(3)
real(8) :: Xnew_Re(3), XnewGDZ(3)

real(8) :: tsub, Bnorm, qhalf, gamma0
real(8) :: Vabs1, Vabs2
real(8) :: Verr, LOWVerr
real(8) :: SpeedChange, FieldVar, Bref
real(8) :: Max, h_used

integer :: k, kmax
logical :: UseGEO

Verr = BetaError / 100.0d0
LOWVerr = BetaError / 10000.0d0

if (h <= 0.0d0) then
    h = 1.0d-6
end if

h_used = h

if (FinalStep) then
    h_used = Lasth
end if

UseGEO = (model(1) == 4 .or. model(1) == 1 .or. model(1) == 5)

if (UseGEO) then
    x0_Re = PositionArray(2,:)
else
    x0_Re = PositionArray(3,:)
end if

x0 = x0_Re * Re_m

v0 = VelocityArray(1,:)

Vabs1 = sqrt(dot_product(v0,v0))

gamma0 = 1.0d0 / sqrt(1.0d0 - (Vabs1/c)**2)

10 continue

if (h_used <= tiny(1.0d0)) then
    print *, "WARNING: BorisYoshida4 timestep became extremely small."
    print *, "h = ", h_used
    return
end if

Tau(1) = W1 * h_used
Tau(2) = W0 * h_used
Tau(3) = W1 * h_used

x = x0
v = v0
tsub = secondTotal

do k = 1, 3

    ! drift half a sub-step
    x = x + 0.5d0*Tau(k)*v
    tsub = tsub + 0.5d0*Tau(k)

    ! rotate in the field at the sub-step midpoint
    call MagneticField(x / Re_m, tsub, Bsub(:,k))

    Bnorm = sqrt(dot_product(Bsub(:,k),Bsub(:,k)))

    if (Bnorm > 0.0d0) then
        qhalf = (Q * Tau(k)) / (2.0d0 * M)
        call BorisRotate(v, Bsub(:,k), Bnorm, M, Q, qhalf, gamma0, Vrot)
        v = Vrot
    end if

    ! drift the other half
    x = x + 0.5d0*Tau(k)*v
    tsub = tsub + 0.5d0*Tau(k)

end do

Vabs2 = sqrt(dot_product(v,v))

SpeedChange = abs(Vabs2 - Vabs1) / Vabs1

! Relative change of B across one full step, estimated from the outer two sub-step samples
Bref = sqrt(dot_product(Bsub(:,2),Bsub(:,2)))

if (Bref > 0.0d0) then
    FieldVar = sqrt(dot_product(Bsub(:,1) - Bsub(:,3), Bsub(:,1) - Bsub(:,3))) / (Bref * SampleSpan)
else
    FieldVar = 0.0d0
end if

if ((adaptivestep .eqv. .TRUE.) .and. (.not. FinalStep)) then

    if ((FieldVar > FieldVarLimit) .or. (SpeedChange > Verr)) then

        h_used = 0.5d0*h_used
        h = h_used

        goto 10

    end if

end if

Xnew_Re = x / Re_m

if (UseGEO) then

    call CoordinateTransform("GEO", "GDZ", &
                             year, day, &
                             secondTotal + h_used, &
                             Xnew_Re, XnewGDZ)

else

    call CoordinateTransform("GSM", "GDZ", &
                             year, day, &
                             secondTotal + h_used, &
                             Xnew_Re, XnewGDZ)

end if

secondTotal = secondTotal + h_used

call TimeCheck(Vabs1, h_used, TimeElapsed)

DistanceTraveled = DistanceTraveled + h_used*Vabs1

if (trapdistcheck .and. .not. mindistcheck) then

    call mindistexamine(Xnew_Re, XnewGDZ, mindistcheck)

end if

if (counter == backsavelim) then

    call OldVariables(VelocityArray, PositionArray, &
                      secondTotal, &
                      OLDPositionArray, &
                      OLDVelocityArray, &
                      OLDsecondTotal)

    counter = 0

end if

VelocityArray(1,:) = v

PositionArray(1,:) = XnewGDZ

if (UseGEO) then
    PositionArray(2,:) = Xnew_Re
else
    PositionArray(3,:) = Xnew_Re
end if

if (adaptivestep .eqv. .FALSE.) then

    h = firsth

else

    if (SpeedChange < LOWVerr) then

        h = 1.1d0*h_used

    else

        h = h_used

    end if

    ! Gyro-percent maximum step, as NewMax does, but from the strongest of the three sub-step fields already computed
    ! (shortest gyro-period, so the cap is conservative) instead of a 4th field evaluation at the new position.
    kmax = maxloc((/ dot_product(Bsub(:,1),Bsub(:,1)), &
                     dot_product(Bsub(:,2),Bsub(:,2)), &
                     dot_product(Bsub(:,3),Bsub(:,3)) /), dim=1)

    if (dot_product(Bsub(:,kmax),Bsub(:,kmax)) > 0.0d0) then
        call TimeStepMax(Bsub(:,kmax), v, R, MaxGyroPercent, Max)
    else
        Max = 1.0d-4
    end if

    if (Max < 1.0d-12) then
        Max = 1.0d-12
    end if

    if (h > Max) then
        h = Max
    end if

end if

if (FinalStep) then
    h = Lasth
end if

counter = counter + 1

steps = steps + 1

end subroutine BorisYoshida4
