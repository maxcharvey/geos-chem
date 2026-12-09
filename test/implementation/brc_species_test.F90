PROGRAM BRC_SPECIES_TEST
  USE BRC_Species_Mod, ONLY : BRC_REQUIRED_SPECIES_ERROR
  IMPLICIT NONE
  INTEGER :: Mask, N, Ids(4)
  CHARACTER(LEN=255) :: Message, Expected
  CHARACTER(LEN=6), PARAMETER :: Names(4) = &
       (/ 'FSOAS ', 'BRCSOA', 'PWTC  ', 'SWTC  ' /)

  ! All required-species presence combinations; optional species are not
  ! inputs to this guard and therefore cannot suppress an independent step.
  DO Mask = 0, 15
     Ids = 1
     Expected = 'brown_carbon: true requires'
     DO N = 1, 4
        IF ( .NOT. BTEST(Mask,N-1) ) THEN
           Ids(N) = 0
           Expected = TRIM(Expected)//' '//TRIM(Names(N))
        ENDIF
     ENDDO
     IF ( Mask == 15 ) Expected = ''
     Message = BRC_REQUIRED_SPECIES_ERROR( Ids )
     IF ( Message /= Expected ) ERROR STOP 'Incorrect required-species error'
  ENDDO
  Message = BRC_REQUIRED_SPECIES_ERROR( (/ -1, 42, -99, 5 /) )
  IF ( Message /= 'brown_carbon: true requires FSOAS PWTC' ) &
       ERROR STOP 'Negative species indices must also fail'
  WRITE(*,'(a)') 'PASS: BrC required-species regression (17 cases)'
END PROGRAM BRC_SPECIES_TEST
