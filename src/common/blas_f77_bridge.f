c
c     Pure Fortran 77 symbol bridge to the reference dgemm_f77 / zgemm_f77
c     shipped in lapack_f77.f (eliminates external -lblas link dependency).
c
      subroutine dgemm(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
      implicit none
      character*1 ta,tb
      integer m,n,k,lda,ldb,ldc
      real *8 alpha,beta,a(lda,*),b(ldb,*),c(ldc,*)
      call dgemm_f77(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
      return
      end
c
      subroutine zgemm(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
      implicit none
      character*1 ta,tb
      integer m,n,k,lda,ldb,ldc
      complex *16 alpha,beta,a(lda,*),b(ldb,*),c(ldc,*)
      call zgemm_f77(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
      return
      end
c
      subroutine moi_reset_entries()
      implicit none
      integer *8 calls
      common /moi_entries/ calls
      calls = 0
      return
      end
c
      subroutine moi_get_entries(icalls)
      implicit none
      integer icalls
      integer *8 calls
      common /moi_entries/ calls
      icalls = int(calls)
      return
      end
