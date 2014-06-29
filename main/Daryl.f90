      program Daryl
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use MPI
      use IOStreamMod 
      use ErrorMod
      use ServiceFunctionMod
      use NonLinSolverMod
      
      implicit none 

! VARIABLE(S)
      type(NLSData), pointer                             :: NLS =>NULL()
      integer                                            :: err 
      integer                                            :: rank
      double precision                                   :: ti, tf
      double precision                                   :: tmin, tmax

      allocate(NLS, stat=err)

! ON DEMARRE MPI
      call MPI_INIT(err)
      if(err /= 0)then 
         err = FAILURE()
         write(IOS_STDOUT,'(a)') 'Echec de l''initialisation de MPI.'
         stop
      endif
      
! ACQUISITION DU RANG DU PROCESSUS
      call MPI_COMM_RANK(MPI_COMM_WORLD, rank, err)
      
! HERE WE GO!
      if(rank == 0)then
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,*)

         
         call SplashScreen()
      endif
      
! INITIALISATION     
      call NLSInitialize(NLS, err)
      
! LANCEMENT DE LA SIMULATION (APOCALYPSE NOW!!!!!)
      call cpu_time(time=ti)

      call NLSSolve(NLS, err)


      if(err /= 0) stop

      call cpu_time(time=tf)
      
      
      call MPI_REDUCE
     &     (
     &     ti, tmin, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &     )
      
      call MPI_REDUCE
     &     (
     &     tf, tmax, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &     )
      
      if(rank == 0) call runtime('', tmin, tmax)

      if(rank == 0)then 
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)') 'DESTRUCTION DU SOLVEUR'
      endif
      call NLSFinalize(NLS, err)
 
      if(err /= 0) write(*,*) 'boo'
      deallocate(NLS)
      
      if(rank == 0)then
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)') 'CIAO!'
      endif
      
      call MPI_FINALIZE(err)
      
      end program Daryl
!======================================================================!
!                                                                      !
!======================================================================!      
