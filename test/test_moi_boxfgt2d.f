      program test_moi_boxfgt2d
      implicit real *8 (a-h,o-z)
      integer iptr1(8),iptr2(8),iptr3(8),ipars(20)
      real *8 dpars(50),timeinfo(20)
      complex *16 zpars(4)
      integer, allocatable :: itree1(:),itree2(:),itree3(:)
      real *8, allocatable :: cent1(:,:),bs1(:),fv1(:,:,:),fv1v(:,:,:)
      real *8, allocatable :: cent2(:,:),bs2(:),pot2(:,:,:),pot2v(:,:,:)
      real *8, allocatable :: cent3(:,:),bs3(:),pot3(:,:,:)
      external fun_mix_init,fun_mix_exact
      external fun_vec_init,fun_vec_exact
      external fun_per_init,fun_per_exact
c
      call prini(6,13)
      pi = 4.0d0*datan(1.0d0)
      nbmax = 32768
      nlmax = 20
      ltreemax = 2*(nlmax + 1) + 17*nbmax + 16
c
      allocate(itree1(ltreemax),cent1(2,nbmax),bs1(0:nlmax))
      allocate(itree2(ltreemax),cent2(2,nbmax),bs2(0:nlmax))
      allocate(itree3(ltreemax),cent3(2,nbmax),bs3(0:nlmax))
      allocate(fv1(1,64,nbmax),pot2(1,64,nbmax),pot3(1,64,nbmax))
      allocate(fv1v(2,64,nbmax),pot2v(2,64,nbmax))
c
      write(*,'(a)') '================================================='
      write(*,'(a)') '  moi_fgt_operator_f77 validation suite (pure .f)'
      write(*,'(a)') '================================================='
      ifail = 0
c
c     ------------------------------------------------------------------
c     Test 1: Single-step mixed-BC localized MOI Gaussian + Fourier mode
c             across delta = 1e-4, 1e-3, 1e-2, 1e-1 (FULL vs CLIP)
c     ------------------------------------------------------------------
      write(*,'(a)') ''
      write(*,'(a)') '[Test 1] Mixed-BC single-step (CLIP vs FULL)'
      eps = 1.0d-11
      epstree = 1.0d-11
      dpars(1) = 0.20d0
      dpars(2) = 0.0d0
      dpars(3) = 0.31d0
      dpars(4) = 0.14d0
      dpars(5) = 0.045d0
c
      call moi_tree_build2d(1,fun_mix_init,dpars,zpars,ipars,epstree,
     1    2,7,1,nbmax,ltreemax,nb1,nl1,lt1,itree1,iptr1,cent1,bs1,
     2    fv1,ier)
      if (ier.ne.0) stop 11
c
      do idel = 1,4
         delta = 10.0d0**(-5 + idel)
         t_step = delta/(4.0d0*dpars(1))
         dpars(2) = t_step
c
         call cpu_time(t0)
         call moi_boxfgt2d(1,delta,eps,1,2,0,nb1,nl1,itree1,iptr1,
     1       cent1,bs1,fv1,nbmax,ltreemax,nb2,nl2,lt2,itree2,iptr2,
     2       cent2,bs2,pot2,timeinfo,ier)
         call cpu_time(t1)
         if (ier.ne.0) stop 12
         dt_full = (t1 - t0)*1000.0d0
c
         call cpu_time(t0)
         call moi_boxfgt2d(1,delta,eps,2,2,0,nb1,nl1,itree1,iptr1,
     1       cent1,bs1,fv1,nbmax,ltreemax,nb3,nl3,lt3,itree3,iptr3,
     2       cent3,bs3,pot3,timeinfo,ier)
         call cpu_time(t1)
         if (ier.ne.0) stop 13
         dt_clip = (t1 - t0)*1000.0d0
c
         call moi_tree_err2d(1,nb3,nl3,itree3,iptr3,cent3,bs3,pot3,
     1       1,fun_mix_exact,dpars,zpars,ipars,el2,einf,wres,nleaf3)
c
         diff_fc = 0.0d0
         if (nb2.eq.nb3) then
            do ib = 1,nb3
               if (itree3(iptr3(4)+ib-1).eq.0) then
                  do j = 1,64
                     dval = dabs(pot2(1,j,ib) - pot3(1,j,ib))
                     if (dval.gt.diff_fc) diff_fc = dval
                  enddo
               endif
            enddo
         endif
c
         write(*,1010) delta,nleaf3,einf,wres,diff_fc,dt_full,dt_clip
         if (einf.gt.5.0d-10 .or. wres.gt.5.0d-10) ifail = ifail + 1
      enddo
 1010 format('  delta=',1pe8.1,' leaves=',i4,' err_inf=',1pe9.2,
     1       ' wall=',1pe8.1,' |FULL-CLIP|=',1pe8.1,
     2       ' ms(F/C)=',0pf6.1,'/',f6.1)
c
c     ------------------------------------------------------------------
c     Test 2: 10-step adaptive semigroup chain u(T) = exp(T*d*Lap) u0
c     ------------------------------------------------------------------
      write(*,'(a)') ''
      write(*,'(a)') '[Test 2] 10-step adaptive semigroup propagation'
      dpars(1) = 0.15d0
      dpars(2) = 0.0d0
      call moi_tree_build2d(1,fun_mix_init,dpars,zpars,ipars,1.0d-11,
     1    2,7,1,nbmax,ltreemax,nb1,nl1,lt1,itree1,iptr1,cent1,bs1,
     2    fv1,ier)
      if (ier.ne.0) stop 21
      dt = 0.005d0
      delta = 4.0d0*dpars(1)*dt
      do istep = 1,10
         call moi_boxfgt2d(1,delta,1.0d-11,2,2,0,nb1,nl1,itree1,iptr1,
     1       cent1,bs1,fv1,nbmax,ltreemax,nb2,nl2,lt2,itree2,iptr2,
     2       cent2,bs2,pot2,timeinfo,ier)
         if (ier.ne.0) stop 22
         call moi_tree_copy2d(1,nb2,nl2,lt2,itree2,iptr2,cent2,bs2,
     1       pot2,nb1,nl1,lt1,itree1,iptr1,cent1,bs1,fv1)
      enddo
      dpars(2) = 10.0d0*dt
      call moi_tree_err2d(1,nb1,nl1,itree1,iptr1,cent1,bs1,fv1,
     1    1,fun_mix_exact,dpars,zpars,ipars,el2,einf,wres,nleaf1)
      write(*,1020) nleaf1,el2,einf,wres
      if (einf.gt.5.0d-10 .or. wres.gt.5.0d-10) ifail = ifail + 1
 1020 format('  10-step T=0.05: leaves=',i4,' err_l2=',1pe9.2,
     1       ' err_inf=',1pe9.2,' wall_res=',1pe8.1)
c
c     ------------------------------------------------------------------
c     Test 3: Multi-channel (nd=2) disparate-scale equilibration
c     ------------------------------------------------------------------
      write(*,'(a)') ''
      write(*,'(a)') '[Test 3] Batched nd=2 scale (1 : 1e-12)'
      dpars(1) = 0.20d0
      dpars(2) = 0.0d0
      dpars(6) = 1.0d-12
      call moi_tree_build2d(2,fun_vec_init,dpars,zpars,ipars,1.0d-12,
     1    3,7,1,nbmax,ltreemax,nb1,nl1,lt1,itree1,iptr1,cent1,bs1,
     2    fv1v,ier)
      if (ier.ne.0) stop 31
      dt = 0.01d0
      delta = 4.0d0*dpars(1)*dt
      call moi_boxfgt2d(2,delta,1.0d-12,2,2,0,nb1,nl1,itree1,iptr1,
     1    cent1,bs1,fv1v,nbmax,ltreemax,nb2,nl2,lt2,itree2,iptr2,
     2    cent2,bs2,pot2v,timeinfo,ier)
      if (ier.ne.0) stop 32
      dpars(2) = dt
      e1_max = 0.0d0
      e2_rel = 0.0d0
      call check_vec2_err(nb2,nl2,itree2,iptr2,cent2,bs2,pot2v,
     1    dpars,zpars,ipars,e1_max,e2_rel)
      write(*,1030) e1_max,e2_rel
      if (e1_max.gt.1.0d-10 .or. e2_rel.gt.1.0d-10) ifail = ifail + 1
 1030 format('  ch1 abs_err=',1pe9.2,'  ch2 (1e-12 scale) rel_err=',
     1       1pe9.2)
c
c     ------------------------------------------------------------------
c     Test 4: Doubly periodic unit square (iroute = 3)
c     ------------------------------------------------------------------
      write(*,'(a)') ''
      write(*,'(a)') '[Test 4] Doubly-periodic [0,1)^2 route (iroute=3)'
      dpars(1) = 0.20d0
      dpars(2) = 0.0d0
      call moi_tree_build2d(1,fun_per_init,dpars,zpars,ipars,1.0d-11,
     1    3,6,2,nbmax,ltreemax,nb1,nl1,lt1,itree1,iptr1,cent1,bs1,
     2    fv1,ier)
      if (ier.ne.0) stop 41
      dt = 0.01d0
      delta = 4.0d0*dpars(1)*dt
      call moi_boxfgt2d(1,delta,1.0d-11,3,1,0,nb1,nl1,itree1,iptr1,
     1    cent1,bs1,fv1,nbmax,ltreemax,nb2,nl2,lt2,itree2,iptr2,
     2    cent2,bs2,pot2,timeinfo,ier)
      if (ier.ne.0) stop 42
      dpars(2) = dt
      call moi_tree_err2d(1,nb2,nl2,itree2,iptr2,cent2,bs2,pot2,
     1    1,fun_per_exact,dpars,zpars,ipars,el2,einf,wres,nleaf2)
      write(*,1040) nleaf2,el2,einf
      if (einf.gt.1.0d-10) ifail = ifail + 1
 1040 format('  periodic leaves=',i4,' err_l2=',1pe9.2,
     1       ' err_inf=',1pe9.2)
c
      write(*,'(a)') '================================================='
      if (ifail.eq.0) then
         write(*,'(a)') '  ALL TESTS PASSED (ifail = 0)'
      else
         write(*,'(a,i3)') '  TESTS FAILED: ifail = ',ifail
         stop 99
      endif
      write(*,'(a)') '================================================='
      deallocate(itree1,cent1,bs1,itree2,cent2,bs2,itree3,cent3,bs3)
      deallocate(fv1,pot2,pot3,fv1v,pot2v)
      stop
      end
c
c
c
      subroutine fun_mix_init(nd,xy,dpars,zpars,ipars,f)
      implicit none
      integer nd,ipars(*)
      real *8 xy(2),dpars(*),f(nd),dp_loc(10)
      complex *16 zpars(*)
      integer i
      do i = 1,5
         dp_loc(i) = dpars(i)
      enddo
      dp_loc(2) = 0.0d0
      call fun_mix_exact(nd,xy,dp_loc,zpars,ipars,f)
      return
      end
c
c     Exact mixed-BC heat solution: Fourier mode + MOI odd Gaussian
      subroutine fun_mix_exact(nd,xy,dpars,zpars,ipars,f)
      implicit none
      integer nd,ipars(*)
      real *8 xy(2),dpars(*),f(nd)
      complex *16 zpars(*)
      real *8 pi,d,t,x0,z0,sig0,sig2,fac,umode,ug,dx,dz1,dz2
      integer mx,mz
      pi = 4.0d0*datan(1.0d0)
      d = dpars(1)
      t = dpars(2)
      x0 = dpars(3)
      z0 = dpars(4)
      sig0 = dpars(5)
c
      umode = dexp(-d*5.0d0*pi*pi*t)*dcos(2.0d0*pi*xy(1))
     1   *dsin(pi*xy(2))
c
      sig2 = sig0*sig0 + 4.0d0*d*t
      fac = (sig0*sig0)/sig2
      ug = 0.0d0
      do mx = -2,2
         dx = xy(1) - x0 - dble(mx)
         do mz = -2,2
            dz1 = xy(2) - (z0 + 2.0d0*dble(mz))
            dz2 = xy(2) - (-z0 + 2.0d0*dble(mz))
            ug = ug + dexp(-(dx*dx + dz1*dz1)/sig2)
     1         - dexp(-(dx*dx + dz2*dz2)/sig2)
         enddo
      enddo
      f(1) = 0.5d0*umode + fac*ug
      return
      end
c
c
c
      subroutine fun_vec_init(nd,xy,dpars,zpars,ipars,f)
      implicit none
      integer nd,ipars(*)
      real *8 xy(2),dpars(*),f(nd),pi
      complex *16 zpars(*)
      pi = 4.0d0*datan(1.0d0)
      f(1) = dcos(2.0d0*pi*xy(1))*dsin(pi*xy(2))
      f(2) = dpars(6)*dsin(4.0d0*pi*xy(1))*dsin(3.0d0*pi*xy(2))
      return
      end
c
      subroutine fun_vec_exact(nd,xy,dpars,zpars,ipars,f)
      implicit none
      integer nd,ipars(*)
      real *8 xy(2),dpars(*),f(nd),pi,d,t
      complex *16 zpars(*)
      pi = 4.0d0*datan(1.0d0)
      d = dpars(1)
      t = dpars(2)
      f(1) = dexp(-d*5.0d0*pi*pi*t)*dcos(2.0d0*pi*xy(1))
     1   *dsin(pi*xy(2))
      f(2) = dpars(6)*dexp(-d*25.0d0*pi*pi*t)
     1   *dsin(4.0d0*pi*xy(1))*dsin(3.0d0*pi*xy(2))
      return
      end
c
      subroutine check_vec2_err(nb,nl,itree,iptr,cent,bs,pot,
     1    dpars,zpars,ipars,e1_max,e2_rel)
      implicit none
      integer nb,nl,itree(*),iptr(8),ipars(*)
      real *8 cent(2,*),bs(0:*),pot(2,64,*),dpars(*),e1_max,e2_rel
      complex *16 zpars(*)
      real *8 snode(8),fejer(8),v2c(8,8),c2v(8,8)
      real *8 pchild(8,8,0:1),mwall(2,8),xy(2),fex(2),half,e2_max,u2_m
      integer ilev,ifst,ilst,ib,iz,ix,idx
      call moi_cheb_tabs8(snode,fejer,v2c,c2v,pchild,mwall)
      e1_max = 0.0d0
      e2_max = 0.0d0
      u2_m = 0.0d0
      do ilev = 0,nl
         half = 0.5d0*bs(ilev)
         ifst = itree(iptr(1)+2*ilev)
         ilst = itree(iptr(1)+2*ilev+1)
         do ib = ifst,ilst
            if (itree(iptr(4)+ib-1).eq.0) then
               do iz = 1,8
                  xy(2) = cent(2,ib) + half*snode(iz)
                  do ix = 1,8
                     xy(1) = cent(1,ib) + half*snode(ix)
                     call fun_vec_exact(2,xy,dpars,zpars,ipars,fex)
                     idx = (iz-1)*8 + ix
                     if (dabs(pot(1,idx,ib)-fex(1)).gt.e1_max) then
                        e1_max = dabs(pot(1,idx,ib) - fex(1))
                     endif
                     if (dabs(pot(2,idx,ib)-fex(2)).gt.e2_max) then
                        e2_max = dabs(pot(2,idx,ib) - fex(2))
                     endif
                     if (dabs(fex(2)).gt.u2_m) u2_m = dabs(fex(2))
                  enddo
               enddo
            endif
         enddo
      enddo
      e2_rel = e2_max/max(1.0d-30,u2_m)
      return
      end
c
c
c
      subroutine fun_per_init(nd,xy,dpars,zpars,ipars,f)
      implicit none
      integer nd,ipars(*)
      real *8 xy(2),dpars(*),f(nd),pi
      complex *16 zpars(*)
      pi = 4.0d0*datan(1.0d0)
      f(1) = dcos(2.0d0*pi*xy(1))*dsin(4.0d0*pi*xy(2))
     1   + 0.5d0*dsin(2.0d0*pi*(xy(1) + xy(2)))
      return
      end
c
      subroutine fun_per_exact(nd,xy,dpars,zpars,ipars,f)
      implicit none
      integer nd,ipars(*)
      real *8 xy(2),dpars(*),f(nd),pi,d,t
      complex *16 zpars(*)
      pi = 4.0d0*datan(1.0d0)
      d = dpars(1)
      t = dpars(2)
      f(1) = dexp(-d*20.0d0*pi*pi*t)*dcos(2.0d0*pi*xy(1))
     1   *dsin(4.0d0*pi*xy(2))
     2   + 0.5d0*dexp(-d*8.0d0*pi*pi*t)*dsin(2.0d0*pi*(xy(1)+xy(2)))
      return
      end
