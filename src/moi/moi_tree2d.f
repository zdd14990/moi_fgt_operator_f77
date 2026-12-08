c
c     ------------------------------------------------------------------
c     moi_tree2d.f
c
c     2D adaptive 2:1 level-restricted Chebyshev quadtree utilities on
c     [0,1]^2 using the flat tree array layout of boxfgt:
c       (nboxes, nlevels, ltree, itree, iptr(8), centers, boxsize, fvals)
c
c     Language subset: fixed-form Fortran 77 + local allocatable arrays.
c     Zero modules, zero derived types, zero external dependencies.
c     ------------------------------------------------------------------
c
      subroutine moi_iptr_pack(nlevels,nboxes,iptr,ltree)
      implicit none
      integer nlevels,nboxes,iptr(8),ltree
      iptr(1) = 1
      iptr(2) = iptr(1) + 2*(nlevels+1)
      iptr(3) = iptr(2) + nboxes
      iptr(4) = iptr(3) + nboxes
      iptr(5) = iptr(4) + nboxes
      iptr(6) = iptr(5) + 4*nboxes
      iptr(7) = iptr(6) + nboxes
      iptr(8) = iptr(7) + 9*nboxes
      ltree = iptr(8)
      return
      end
c
c
c
      subroutine moi_cheb_tabs8(snode,fejer,v2c,c2v,pchild,mwall)
      implicit none
      real *8 snode(8),fejer(8),v2c(8,8),c2v(8,8)
      real *8 pchild(8,8,0:1),mwall(2,8)
      integer is_init,j,k,ih,m
      real *8 pi,th,xi,tk(0:7),acc
      real *8 sn_sv(8),fj_sv(8),v2c_sv(8,8),c2v_sv(8,8)
      real *8 pch_sv(8,8,0:1),mw_sv(2,8),walls(2)
      save is_init,sn_sv,fj_sv,v2c_sv,c2v_sv,pch_sv,mw_sv
      data is_init /0/
c
      if (is_init.eq.0) then
         pi = 4.0d0*datan(1.0d0)
         do j = 1,8
            th = dble(17 - 2*j)*pi/16.0d0
            sn_sv(j) = dcos(th)
            do k = 0,7
               c2v_sv(j,k+1) = dcos(dble(k)*th)
               v2c_sv(k+1,j) = (2.0d0/8.0d0)*dcos(dble(k)*th)
            enddo
            v2c_sv(1,j) = 0.5d0*v2c_sv(1,j)
            fj_sv(j) = 1.0d0
            do k = 1,4
               fj_sv(j) = fj_sv(j)
     1            - 2.0d0*dcos(dble(2*k)*th)/dble(4*k*k - 1)
            enddo
            fj_sv(j) = fj_sv(j)*(2.0d0/8.0d0)
         enddo
c
c        1D parent-to-child prolongation on [-1,0] (ih=0) & [0,1] (ih=1)
         do ih = 0,1
            do j = 1,8
               if (ih.eq.0) then
                  xi = 0.5d0*(sn_sv(j) - 1.0d0)
               else
                  xi = 0.5d0*(sn_sv(j) + 1.0d0)
               endif
               tk(0) = 1.0d0
               tk(1) = xi
               do k = 2,7
                  tk(k) = 2.0d0*xi*tk(k-1) - tk(k-2)
               enddo
               do m = 1,8
                  acc = 0.0d0
                  do k = 0,7
                     acc = acc + tk(k)*v2c_sv(k+1,m)
                  enddo
                  pch_sv(j,m,ih) = acc
               enddo
            enddo
         enddo
c
c        1D endpoint evaluation weights at xi = -1 and xi = +1
         walls(1) = -1.0d0
         walls(2) = 1.0d0
         do ih = 1,2
            xi = walls(ih)
            tk(0) = 1.0d0
            tk(1) = xi
            do k = 2,7
               tk(k) = 2.0d0*xi*tk(k-1) - tk(k-2)
            enddo
            do m = 1,8
               acc = 0.0d0
               do k = 0,7
                  acc = acc + tk(k)*v2c_sv(k+1,m)
               enddo
               mw_sv(ih,m) = acc
            enddo
         enddo
         is_init = 1
      endif
c
      do j = 1,8
         snode(j) = sn_sv(j)
         fejer(j) = fj_sv(j)
         mwall(1,j) = mw_sv(1,j)
         mwall(2,j) = mw_sv(2,j)
         do k = 1,8
            v2c(k,j) = v2c_sv(k,j)
            c2v(k,j) = c2v_sv(k,j)
            pchild(k,j,0) = pch_sv(k,j,0)
            pchild(k,j,1) = pch_sv(k,j,1)
         enddo
      enddo
      return
      end
c
c
c
      subroutine moi_prolong_box8(nd,pchild,vpar,vch)
      implicit none
      integer nd
      real *8 pchild(8,8,0:1),vpar(nd,64),vch(nd,64,4)
      real *8 tmp(8,8)
      integer c,hx,hz,ind,ix,iz,mx,mz,idx
      real *8 acc
c
      do c = 1,4
         hx = mod(c-1,2)
         hz = (c-1)/2
         do ind = 1,nd
            do mz = 1,8
               do ix = 1,8
                  acc = 0.0d0
                  do mx = 1,8
                     idx = (mz-1)*8 + mx
                     acc = acc + pchild(ix,mx,hx)*vpar(ind,idx)
                  enddo
                  tmp(ix,mz) = acc
               enddo
            enddo
            do iz = 1,8
               do ix = 1,8
                  acc = 0.0d0
                  do mz = 1,8
                     acc = acc + pchild(iz,mz,hz)*tmp(ix,mz)
                  enddo
                  idx = (iz-1)*8 + ix
                  vch(ind,idx,c) = acc
               enddo
            enddo
         enddo
      enddo
      return
      end
c
c
c
      subroutine moi_sample_box8(nd,fun,dpars,zpars,ipars,
     1    cx,cz,bs,snode,fbox)
      implicit none
      integer nd,ipars(*)
      real *8 dpars(*),cx,cz,bs,snode(8),fbox(nd,64)
      complex *16 zpars(*)
      external fun
      real *8 xy(2),fpt(64),half
      integer iz,ix,idx,ind
c
      half = 0.5d0*bs
      do iz = 1,8
         xy(2) = cz + half*snode(iz)
         do ix = 1,8
            xy(1) = cx + half*snode(ix)
            call fun(nd,xy,dpars,zpars,ipars,fpt)
            idx = (iz-1)*8 + ix
            do ind = 1,nd
               fbox(ind,idx) = fpt(ind)
            enddo
         enddo
      enddo
      return
      end
c
c
c
      subroutine moi_box_find_rc(nbox,ilev_a,icol_a,irow_a,ich_a,
     1    lev,ic,ir,ib_found)
      implicit none
      integer nbox,lev,ic,ir,ib_found
      integer ilev_a(*),icol_a(*),irow_a(*),ich_a(4,*)
      integer ib,lcur,nbits,bitx,bitz,c
c
c     O(lev) top-down descent from root box 1 (lev=0, icol=1, irow=1)
      ib_found = 0
      if (nbox.lt.1 .or. lev.lt.0) return
      if (ic.lt.1 .or. ic.gt.2**lev) return
      if (ir.lt.1 .or. ir.gt.2**lev) return
      ib = 1
      do lcur = 0,lev-1
         if (ich_a(1,ib).eq.0) return
         nbits = lev - 1 - lcur
         bitx = mod((ic-1)/(2**nbits),2)
         bitz = mod((ir-1)/(2**nbits),2)
         c = 1 + bitx + 2*bitz
         ib = ich_a(c,ib)
         if (ib.le.0 .or. ib.gt.nbox) return
      enddo
      if (ilev_a(ib).eq.lev .and. icol_a(ib).eq.ic .and.
     1    irow_a(ib).eq.ir) then
         ib_found = ib
      endif
      return
      end
c
c
c
      subroutine moi_leaf_cover_rc(nbox,ilev_a,icol_a,irow_a,ich_a,
     1    lev,ic,ir,ib_leaf)
      implicit none
      integer nbox,lev,ic,ir,ib_leaf
      integer ilev_a(*),icol_a(*),irow_a(*),ich_a(4,*)
      integer ib,lcur,nbits,bitx,bitz,c
c
c     Find leaf box (level <= lev) covering cell (lev, ic, ir)
      ib_leaf = 0
      if (nbox.lt.1 .or. lev.lt.0) return
      ib = 1
      do lcur = 0,lev-1
         if (ich_a(1,ib).eq.0) then
            ib_leaf = ib
            return
         endif
         nbits = lev - 1 - lcur
         bitx = mod((ic-1)/(2**nbits),2)
         bitz = mod((ir-1)/(2**nbits),2)
         c = 1 + bitx + 2*bitz
         ib = ich_a(c,ib)
         if (ib.le.0 .or. ib.gt.nbox) return
      enddo
      if (ich_a(1,ib).eq.0) ib_leaf = ib
      return
      end
c
c
c
      subroutine moi_pack_level_sorted(nd,nbox_raw,ilev_a,icol_a,
     1    irow_a,ipar_a,ich_a,val_a,iperx,nbmax,ltreemax,
     2    nboxes,nlevels,ltree,itree,iptr,centers,boxsize,fvals,ier)
      implicit none
      integer nd,nbox_raw,iperx,nbmax,ltreemax
      integer ilev_a(*),icol_a(*),irow_a(*),ipar_a(*),ich_a(4,*)
      real *8 val_a(nd,64,*)
      integer nboxes,nlevels,ltree,itree(*),iptr(8),ier
      real *8 centers(2,*),boxsize(0:*),fvals(nd,64,*)
c
      integer lcount(0:25),lstart(0:26)
      integer, allocatable :: perm(:),invp(:)
      integer ib,l,maxl,idx,nb,j,k,ip_old,ic_old,iper_coll
      real *8 w
c
      ier = 0
      maxl = 0
      nb = 0
      do ib = 1,nbox_raw
         if (ilev_a(ib).ge.0) then
            nb = nb + 1
            if (ilev_a(ib).gt.maxl) maxl = ilev_a(ib)
         endif
      enddo
      nboxes = nb
      nlevels = maxl
      call moi_iptr_pack(nlevels,nboxes,iptr,ltree)
      if (nboxes.gt.nbmax .or. ltree.gt.ltreemax) then
         ier = 2
         return
      endif
c
      allocate(perm(nboxes),invp(nbox_raw))
      do l = 0,nlevels
         lcount(l) = 0
      enddo
      do ib = 1,nbox_raw
         invp(ib) = 0
         if (ilev_a(ib).ge.0) then
            l = ilev_a(ib)
            lcount(l) = lcount(l) + 1
         endif
      enddo
      lstart(0) = 1
      do l = 0,nlevels
         lstart(l+1) = lstart(l) + lcount(l)
         lcount(l) = 0
      enddo
      do ib = 1,nbox_raw
         if (ilev_a(ib).ge.0) then
            l = ilev_a(ib)
            idx = lstart(l) + lcount(l)
            lcount(l) = lcount(l) + 1
            perm(idx) = ib
            invp(ib) = idx
         endif
      enddo
c
      do k = 1,ltree
         itree(k) = 0
      enddo
      do l = 0,nlevels
         boxsize(l) = 1.0d0/(2.0d0**l)
         if (lcount(l).gt.0) then
            itree(iptr(1)+2*l) = lstart(l)
            itree(iptr(1)+2*l+1) = lstart(l) + lcount(l) - 1
         else
            itree(iptr(1)+2*l) = 1
            itree(iptr(1)+2*l+1) = 0
         endif
      enddo
c
      do idx = 1,nboxes
         ib = perm(idx)
         l = ilev_a(ib)
         w = boxsize(l)
         centers(1,idx) = (dble(icol_a(ib)) - 0.5d0)*w
         centers(2,idx) = (dble(irow_a(ib)) - 0.5d0)*w
         itree(iptr(2)+idx-1) = l
         ip_old = ipar_a(ib)
         if (ip_old.le.0) then
            itree(iptr(3)+idx-1) = -1
         else
            itree(iptr(3)+idx-1) = invp(ip_old)
         endif
         if (ich_a(1,ib).eq.0) then
            itree(iptr(4)+idx-1) = 0
            do j = 1,4
               itree(iptr(5)+4*(idx-1)+j-1) = -1
            enddo
            do j = 1,64
               do k = 1,nd
                  fvals(k,j,idx) = val_a(k,j,ib)
               enddo
            enddo
         else
            itree(iptr(4)+idx-1) = 4
            do j = 1,4
               ic_old = ich_a(j,ib)
               itree(iptr(5)+4*(idx-1)+j-1) = invp(ic_old)
            enddo
            do j = 1,64
               do k = 1,nd
                  fvals(k,j,idx) = 0.0d0
               enddo
            enddo
         endif
      enddo
c
      iper_coll = 0
      if (iperx.eq.2) iper_coll = 1
      call computecoll(2,nlevels,nboxes,itree(iptr(1)),boxsize,
     1    centers,itree(iptr(3)),itree(iptr(4)),itree(iptr(5)),
     2    iper_coll,itree(iptr(6)),itree(iptr(7)))
c
      deallocate(perm,invp)
      return
      end
c
c
c
      subroutine moi_tree_build2d(nd,fun,dpars,zpars,ipars,epstree,
     1    minlev,maxlev,iperx,nbmax,ltreemax,nboxes,nlevels,ltree,
     2    itree,iptr,centers,boxsize,fvals,ier)
c
c     Build a 2:1 level-restricted Chebyshev (norder=8) quadtree on
c     [0,1]^2 resolving fun(nd,xy,dpars,zpars,ipars,f) to tolerance
c     epstree between levels [minlev, maxlev].
c       iperx = 1: periodic in x, bounded in z in [0,1] (MOI physical)
c       iperx = 2: doubly periodic on [0,1)^2
c
      implicit none
      integer nd,ipars(*),minlev,maxlev,iperx,nbmax,ltreemax
      integer nboxes,nlevels,ltree,itree(*),iptr(8),ier
      real *8 dpars(*),epstree,centers(2,*),boxsize(0:*)
      real *8 fvals(nd,64,*)
      complex *16 zpars(*)
      external fun
c
      real *8 snode(8),fejer(8),v2c(8,8),c2v(8,8)
      real *8 pchild(8,8,0:1),mwall(2,8)
      integer, allocatable :: ilev_a(:),icol_a(:),irow_a(:)
      integer, allocatable :: ipar_a(:),ich_a(:,:)
      real *8, allocatable :: val_a(:,:,:)
      real *8, allocatable :: vch_interp(:,:,:),vch_exact(:,:,:)
      integer cap,nb,ib,c,hx,hz,l,ncell,dx,dz,ic_n,ir_n,ib_cov
      integer ind,ix,iz,idx,npass,isplit,need_split
      real *8 cx,cz,bs,cx_c,cz_c,bs_c,err2,emax,wt,diff,tol_box
c
      ier = 0
      if (nd.lt.1 .or. minlev.lt.0 .or. maxlev.lt.minlev .or.
     1    maxlev.gt.18) then
         ier = 1
         return
      endif
      call moi_cheb_tabs8(snode,fejer,v2c,c2v,pchild,mwall)
c
      cap = max(nbmax,1024)
      allocate(ilev_a(cap),icol_a(cap),irow_a(cap),ipar_a(cap))
      allocate(ich_a(4,cap),val_a(nd,64,cap))
      allocate(vch_interp(nd,64,4),vch_exact(nd,64,4))
c
      nb = 1
      ilev_a(1) = 0
      icol_a(1) = 1
      irow_a(1) = 1
      ipar_a(1) = 0
      do c = 1,4
         ich_a(c,1) = 0
      enddo
      call moi_sample_box8(nd,fun,dpars,zpars,ipars,0.5d0,0.5d0,
     1    1.0d0,snode,val_a(1,1,1))
c
c     Top-down adaptive refinement
      ib = 1
 100  continue
      if (ib.le.nb) then
         if (ich_a(1,ib).eq.0) then
            l = ilev_a(ib)
            need_split = 0
            if (l.lt.minlev) then
               need_split = 1
            elseif (l.lt.maxlev .and. epstree.gt.0.0d0) then
               bs = 1.0d0/(2.0d0**l)
               cx = (dble(icol_a(ib)) - 0.5d0)*bs
               cz = (dble(irow_a(ib)) - 0.5d0)*bs
               call moi_prolong_box8(nd,pchild,val_a(1,1,ib),
     1             vch_interp)
               bs_c = 0.5d0*bs
               err2 = 0.0d0
               emax = 0.0d0
               do c = 1,4
                  hx = mod(c-1,2)
                  hz = (c-1)/2
                  cx_c = cx + (dble(hx) - 0.5d0)*bs_c
                  cz_c = cz + (dble(hz) - 0.5d0)*bs_c
                  call moi_sample_box8(nd,fun,dpars,zpars,ipars,
     1                cx_c,cz_c,bs_c,snode,vch_exact(1,1,c))
                  do iz = 1,8
                     do ix = 1,8
                        wt = 0.25d0*bs_c*bs_c*fejer(ix)*fejer(iz)
                        idx = (iz-1)*8 + ix
                        do ind = 1,nd
                           diff = dabs(vch_interp(ind,idx,c)
     1                        - vch_exact(ind,idx,c))
                           err2 = err2 + wt*diff*diff
                           if (diff.gt.emax) emax = diff
                        enddo
                     enddo
                  enddo
               enddo
               tol_box = epstree
               if (max(dsqrt(err2),emax).gt.tol_box) need_split = 1
            endif
c
            if (need_split.eq.1) then
               if (nb + 4.gt.cap) then
                  ier = 2
                  goto 900
               endif
               bs = 1.0d0/(2.0d0**l)
               cx = (dble(icol_a(ib)) - 0.5d0)*bs
               cz = (dble(irow_a(ib)) - 0.5d0)*bs
               bs_c = 0.5d0*bs
               do c = 1,4
                  hx = mod(c-1,2)
                  hz = (c-1)/2
                  nb = nb + 1
                  ich_a(c,ib) = nb
                  ilev_a(nb) = l + 1
                  icol_a(nb) = 2*icol_a(ib) - 1 + hx
                  irow_a(nb) = 2*irow_a(ib) - 1 + hz
                  ipar_a(nb) = ib
                  ich_a(1,nb) = 0
                  ich_a(2,nb) = 0
                  ich_a(3,nb) = 0
                  ich_a(4,nb) = 0
                  if (l.lt.minlev) then
                     cx_c = cx + (dble(hx) - 0.5d0)*bs_c
                     cz_c = cz + (dble(hz) - 0.5d0)*bs_c
                     call moi_sample_box8(nd,fun,dpars,zpars,ipars,
     1                   cx_c,cz_c,bs_c,snode,val_a(1,1,nb))
                  else
                     do idx = 1,64
                        do ind = 1,nd
                           val_a(ind,idx,nb) = vch_exact(ind,idx,c)
                        enddo
                     enddo
                  endif
               enddo
            endif
         endif
         ib = ib + 1
         goto 100
      endif
c
c     2:1 level-restriction balance sweep
      do npass = 1,30
         isplit = 0
         ib = 1
 200     continue
         if (ib.le.nb) then
            if (ich_a(1,ib).eq.0 .and. ilev_a(ib).ge.2) then
               l = ilev_a(ib)
               ncell = 2**l
               do dz = -1,1
                  do dx = -1,1
                     if (dx.ne.0 .or. dz.ne.0) then
                        ic_n = icol_a(ib) + dx
                        ir_n = irow_a(ib) + dz
                        if (iperx.ge.1) then
                           if (ic_n.lt.1) ic_n = ic_n + ncell
                           if (ic_n.gt.ncell) ic_n = ic_n - ncell
                        endif
                        if (iperx.eq.2) then
                           if (ir_n.lt.1) ir_n = ir_n + ncell
                           if (ir_n.gt.ncell) ir_n = ir_n - ncell
                        endif
                        if (ic_n.ge.1 .and. ic_n.le.ncell .and.
     1                      ir_n.ge.1 .and. ir_n.le.ncell) then
                           call moi_leaf_cover_rc(nb,ilev_a,icol_a,
     1                         irow_a,ich_a,l,ic_n,ir_n,ib_cov)
                           if (ib_cov.gt.0) then
                              if (ilev_a(ib_cov).lt.l - 1) then
                                 if (nb + 4.gt.cap) then
                                    ier = 2
                                    goto 900
                                 endif
                                 bs = 1.0d0/(2.0d0**ilev_a(ib_cov))
                                 cx = (dble(icol_a(ib_cov))-0.5d0)*bs
                                 cz = (dble(irow_a(ib_cov))-0.5d0)*bs
                                 bs_c = 0.5d0*bs
                                 do c = 1,4
                                    hx = mod(c-1,2)
                                    hz = (c-1)/2
                                    nb = nb + 1
                                    ich_a(c,ib_cov) = nb
                                    ilev_a(nb) = ilev_a(ib_cov) + 1
                                    icol_a(nb) = 2*icol_a(ib_cov)-1+hx
                                    irow_a(nb) = 2*irow_a(ib_cov)-1+hz
                                    ipar_a(nb) = ib_cov
                                    ich_a(1,nb) = 0
                                    ich_a(2,nb) = 0
                                    ich_a(3,nb) = 0
                                    ich_a(4,nb) = 0
                                    cx_c = cx + (dble(hx)-0.5d0)*bs_c
                                    cz_c = cz + (dble(hz)-0.5d0)*bs_c
                                    call moi_sample_box8(nd,fun,dpars,
     1                                  zpars,ipars,cx_c,cz_c,bs_c,
     2                                  snode,val_a(1,1,nb))
                                 enddo
                                 isplit = isplit + 1
                              endif
                           endif
                        endif
                     endif
                  enddo
               enddo
            endif
            ib = ib + 1
            goto 200
         endif
         if (isplit.eq.0) goto 250
      enddo
 250  continue
c
      call moi_pack_level_sorted(nd,nb,ilev_a,icol_a,irow_a,ipar_a,
     1    ich_a,val_a,iperx,nbmax,ltreemax,nboxes,nlevels,ltree,
     2    itree,iptr,centers,boxsize,fvals,ier)
c
 900  continue
      deallocate(ilev_a,icol_a,irow_a,ipar_a,ich_a,val_a)
      deallocate(vch_interp,vch_exact)
      return
      end
c
c
c
      subroutine moi_tree_lincomb2d(nd,nterm,alpha,nboxes_arr,
     1    nlev_arr,itree_all,iptr_all,centers_all,boxsize_all,
     2    fvals_all,nbstride,ltstride,nlstride,epstree,minlev,
     3    ifcoarsen,iperx,nbmax,ltreemax,nboxes_out,nlev_out,
     4    ltree_out,itree_out,iptr_out,centers_out,boxsize_out,
     5    fvals_out,ier)
c
c     Compute u_out = sum_{m=1}^{nterm} alpha(m) * u_m on the exact
c     union of the nterm input trees on [0,1]^2, with 2:1 balance
c     and optional 2:1 level-restricted bottom-up coarsening.
c
      implicit none
      integer nd,nterm,nbstride,ltstride,nlstride,minlev,ifcoarsen
      integer iperx,nbmax,ltreemax,nboxes_out,nlev_out,ltree_out,ier
      integer nboxes_arr(nterm),nlev_arr(nterm)
      integer itree_all(ltstride,nterm),iptr_all(8,nterm)
      integer itree_out(*),iptr_out(8)
      real *8 alpha(nterm),epstree
      real *8 centers_all(2,nbstride,nterm)
      real *8 boxsize_all(0:nlstride,nterm)
      real *8 fvals_all(nd,64,nbstride,nterm)
      real *8 centers_out(2,*),boxsize_out(0:*),fvals_out(nd,64,*)
c
      real *8 snode(8),fejer(8),v2c(8,8),c2v(8,8)
      real *8 pchild(8,8,0:1),mwall(2,8)
      integer, allocatable :: ilev_a(:),icol_a(:),irow_a(:)
      integer, allocatable :: ipar_a(:),ich_a(:,:),iseed(:)
      real *8, allocatable :: val_a(:,:,:),vterm(:,:,:),vch(:,:,:)
      integer cap,nb,m,ilev,ifst,ilst,ibox,ic_t,ir_t,ib_u,c,hx,hz
      integer ib,l,ncell,dx,dz,ic_n,ir_n,ib_cov,npass,isplit,ind,idx
      integer lmax_u,icoarse,can_coarse,kc,ix,iz,kch(4)
      real *8 w,vpar_try(64),vrec(64,4),tmp1(8,8),acc,err2,emax,wt,bs_c
c
      ier = 0
      if (nd.lt.1 .or. nterm.lt.1) then
         ier = 1
         return
      endif
      call moi_cheb_tabs8(snode,fejer,v2c,c2v,pchild,mwall)
c
      cap = nbmax
      do m = 1,nterm
         cap = max(cap,4*nboxes_arr(m) + 256)
      enddo
      allocate(ilev_a(cap),icol_a(cap),irow_a(cap),ipar_a(cap))
      allocate(ich_a(4,cap),iseed(cap),val_a(nd,64,cap))
      allocate(vterm(nd,64,cap),vch(nd,64,4))
c
c     1. Initialize union tree topology with root box 1
      nb = 1
      ilev_a(1) = 0
      icol_a(1) = 1
      irow_a(1) = 1
      ipar_a(1) = 0
      do c = 1,4
         ich_a(c,1) = 0
      enddo
c
c     Refine union tree to contain every internal split of all nterm trees
      do m = 1,nterm
         do ilev = 0,nlev_arr(m)
            ifst = itree_all(iptr_all(1,m)+2*ilev,m)
            ilst = itree_all(iptr_all(1,m)+2*ilev+1,m)
            w = boxsize_all(ilev,m)
            do ibox = ifst,ilst
               if (itree_all(iptr_all(4,m)+ibox-1,m).eq.4) then
                  ic_t = nint(centers_all(1,ibox,m)/w + 0.5d0)
                  ir_t = nint(centers_all(2,ibox,m)/w + 0.5d0)
                  call moi_box_find_rc(nb,ilev_a,icol_a,irow_a,ich_a,
     1                ilev,ic_t,ir_t,ib_u)
                  if (ib_u.gt.0) then
                     if (ich_a(1,ib_u).eq.0) then
                        if (nb + 4.gt.cap) then
                           ier = 2
                           goto 900
                        endif
                        do c = 1,4
                           hx = mod(c-1,2)
                           hz = (c-1)/2
                           nb = nb + 1
                           ich_a(c,ib_u) = nb
                           ilev_a(nb) = ilev + 1
                           icol_a(nb) = 2*ic_t - 1 + hx
                           irow_a(nb) = 2*ir_t - 1 + hz
                           ipar_a(nb) = ib_u
                           ich_a(1,nb) = 0
                           ich_a(2,nb) = 0
                           ich_a(3,nb) = 0
                           ich_a(4,nb) = 0
                        enddo
                     endif
                  endif
               endif
            enddo
         enddo
      enddo
c
c     Ensure minlev and 2:1 level restriction on union topology
      ib = 1
 110  continue
      if (ib.le.nb) then
         if (ich_a(1,ib).eq.0 .and. ilev_a(ib).lt.minlev) then
            if (nb + 4.gt.cap) then
               ier = 2
               goto 900
            endif
            do c = 1,4
               hx = mod(c-1,2)
               hz = (c-1)/2
               nb = nb + 1
               ich_a(c,ib) = nb
               ilev_a(nb) = ilev_a(ib) + 1
               icol_a(nb) = 2*icol_a(ib) - 1 + hx
               irow_a(nb) = 2*irow_a(ib) - 1 + hz
               ipar_a(nb) = ib
               ich_a(1,nb) = 0
               ich_a(2,nb) = 0
               ich_a(3,nb) = 0
               ich_a(4,nb) = 0
            enddo
         endif
         ib = ib + 1
         goto 110
      endif
c
      do npass = 1,30
         isplit = 0
         ib = 1
 120     continue
         if (ib.le.nb) then
            if (ich_a(1,ib).eq.0 .and. ilev_a(ib).ge.2) then
               l = ilev_a(ib)
               ncell = 2**l
               do dz = -1,1
                  do dx = -1,1
                     if (dx.ne.0 .or. dz.ne.0) then
                        ic_n = icol_a(ib) + dx
                        ir_n = irow_a(ib) + dz
                        if (iperx.ge.1) then
                           if (ic_n.lt.1) ic_n = ic_n + ncell
                           if (ic_n.gt.ncell) ic_n = ic_n - ncell
                        endif
                        if (iperx.eq.2) then
                           if (ir_n.lt.1) ir_n = ir_n + ncell
                           if (ir_n.gt.ncell) ir_n = ir_n - ncell
                        endif
                        if (ic_n.ge.1 .and. ic_n.le.ncell .and.
     1                      ir_n.ge.1 .and. ir_n.le.ncell) then
                           call moi_leaf_cover_rc(nb,ilev_a,icol_a,
     1                         irow_a,ich_a,l,ic_n,ir_n,ib_cov)
                           if (ib_cov.gt.0) then
                              if (ilev_a(ib_cov).lt.l - 1) then
                                 if (nb + 4.gt.cap) then
                                    ier = 2
                                    goto 900
                                 endif
                                 do c = 1,4
                                    hx = mod(c-1,2)
                                    hz = (c-1)/2
                                    nb = nb + 1
                                    ich_a(c,ib_cov) = nb
                                    ilev_a(nb) = ilev_a(ib_cov) + 1
                                    icol_a(nb) = 2*icol_a(ib_cov)-1+hx
                                    irow_a(nb) = 2*irow_a(ib_cov)-1+hz
                                    ipar_a(nb) = ib_cov
                                    ich_a(1,nb) = 0
                                    ich_a(2,nb) = 0
                                    ich_a(3,nb) = 0
                                    ich_a(4,nb) = 0
                                 enddo
                                 isplit = isplit + 1
                              endif
                           endif
                        endif
                     endif
                  enddo
               enddo
            endif
            ib = ib + 1
            goto 120
         endif
         if (isplit.eq.0) goto 130
      enddo
 130  continue
c
c     2. Prolong each input tree onto union leaves and accumulate
      do ib = 1,nb
         do idx = 1,64
            do ind = 1,nd
               val_a(ind,idx,ib) = 0.0d0
            enddo
         enddo
      enddo
c
      lmax_u = 0
      do ib = 1,nb
         if (ilev_a(ib).gt.lmax_u) lmax_u = ilev_a(ib)
      enddo
c
      do m = 1,nterm
         if (dabs(alpha(m)).gt.0.0d0) then
            do ib = 1,nb
               iseed(ib) = 0
               do idx = 1,64
                  do ind = 1,nd
                     vterm(ind,idx,ib) = 0.0d0
                  enddo
               enddo
            enddo
c           Seed leaves of tree m into matching union boxes
            do ilev = 0,nlev_arr(m)
               ifst = itree_all(iptr_all(1,m)+2*ilev,m)
               ilst = itree_all(iptr_all(1,m)+2*ilev+1,m)
               w = boxsize_all(ilev,m)
               do ibox = ifst,ilst
                  if (itree_all(iptr_all(4,m)+ibox-1,m).eq.0) then
                     ic_t = nint(centers_all(1,ibox,m)/w + 0.5d0)
                     ir_t = nint(centers_all(2,ibox,m)/w + 0.5d0)
                     call moi_box_find_rc(nb,ilev_a,icol_a,irow_a,
     1                   ich_a,ilev,ic_t,ir_t,ib_u)
                     if (ib_u.gt.0) then
                        iseed(ib_u) = 1
                        do idx = 1,64
                           do ind = 1,nd
                              vterm(ind,idx,ib_u) =
     1                           fvals_all(ind,idx,ibox,m)
                           enddo
                        enddo
                     endif
                  endif
               enddo
            enddo
c           Prolong seeded values down to union leaves level by level
            do l = 0,lmax_u-1
               do ib = 1,nb
                  if (ilev_a(ib).eq.l .and. ich_a(1,ib).ne.0 .and.
     1                iseed(ib).eq.1) then
                     call moi_prolong_box8(nd,pchild,
     1                   vterm(1,1,ib),vch)
                     do c = 1,4
                        kc = ich_a(c,ib)
                        iseed(kc) = 1
                        do idx = 1,64
                           do ind = 1,nd
                              vterm(ind,idx,kc) = vch(ind,idx,c)
                           enddo
                        enddo
                     enddo
                  endif
               enddo
            enddo
            do ib = 1,nb
               if (ich_a(1,ib).eq.0) then
                  do idx = 1,64
                     do ind = 1,nd
                        val_a(ind,idx,ib) = val_a(ind,idx,ib)
     1                     + alpha(m)*vterm(ind,idx,ib)
                     enddo
                  enddo
               endif
            enddo
         endif
      enddo
c
c     3. Optional bottom-up 2:1 level-restricted coarsening
      if (ifcoarsen.eq.1 .and. epstree.gt.0.0d0) then
         do l = lmax_u-1,minlev,-1
            icoarse = 0
            do ib = 1,nb
               if (ilev_a(ib).eq.l .and. ich_a(1,ib).ne.0) then
                  can_coarse = 1
                  do c = 1,4
                     kch(c) = ich_a(c,ib)
                     if (ich_a(1,kch(c)).ne.0) can_coarse = 0
                  enddo
c                 Check 2:1 neighbor safety before coarsening ib to level l
                  if (can_coarse.eq.1) then
                     ncell = 2**l
                     do dz = -1,1
                        do dx = -1,1
                           if (dx.ne.0 .or. dz.ne.0) then
                              ic_n = icol_a(ib) + dx
                              ir_n = irow_a(ib) + dz
                              if (iperx.ge.1) then
                                 if (ic_n.lt.1) ic_n = ic_n + ncell
                                 if (ic_n.gt.ncell) ic_n = ic_n - ncell
                              endif
                              if (iperx.eq.2) then
                                 if (ir_n.lt.1) ir_n = ir_n + ncell
                                 if (ir_n.gt.ncell) ir_n = ir_n - ncell
                              endif
                              if (ic_n.ge.1 .and. ic_n.le.ncell .and.
     1                            ir_n.ge.1 .and. ir_n.le.ncell) then
                                 call moi_box_find_rc(nb,ilev_a,icol_a,
     1                               irow_a,ich_a,l,ic_n,ir_n,ib_cov)
                                 if (ib_cov.gt.0) then
                                    if (ich_a(1,ib_cov).ne.0) then
                                       do c = 1,4
                                          kc = ich_a(c,ib_cov)
                                          if (ich_a(1,kc).ne.0) then
                                             can_coarse = 0
                                          endif
                                       enddo
                                    endif
                                 endif
                              endif
                           endif
                        enddo
                     enddo
                  endif
c
                  if (can_coarse.eq.1) then
c                    Least-squares / Chebyshev projection from 4 children
c                    Evaluate parent 8x8 nodes via child interpolation
                     err2 = 0.0d0
                     emax = 0.0d0
                     bs_c = 1.0d0/(2.0d0**(l+1))
                     do ind = 1,nd
                        call moi_restrict_parent8(snode,v2c,
     1                      val_a(ind,1,kch(1)),val_a(ind,1,kch(2)),
     2                      val_a(ind,1,kch(3)),val_a(ind,1,kch(4)),
     3                      nd,vpar_try)
                        call moi_prolong_box8(1,pchild,vpar_try,vrec)
                        do c = 1,4
                           do iz = 1,8
                              do ix = 1,8
                                 wt = 0.25d0*bs_c*bs_c
     1                              *fejer(ix)*fejer(iz)
                                 idx = (iz-1)*8 + ix
                                 acc = dabs(vrec(idx,c)
     1                              - val_a(ind,idx,kch(c)))
                                 err2 = err2 + wt*acc*acc
                                 if (acc.gt.emax) emax = acc
                              enddo
                           enddo
                        enddo
                     enddo
                     if (max(dsqrt(err2),emax).le.epstree) then
                        do ind = 1,nd
                           call moi_restrict_parent8(snode,v2c,
     1                         val_a(ind,1,kch(1)),val_a(ind,1,kch(2)),
     2                         val_a(ind,1,kch(3)),val_a(ind,1,kch(4)),
     3                         nd,vpar_try)
                           do idx = 1,64
                              val_a(ind,idx,ib) = vpar_try(idx)
                           enddo
                        enddo
                        do c = 1,4
                           ilev_a(kch(c)) = -1
                           ich_a(c,ib) = 0
                        enddo
                        icoarse = icoarse + 1
                     endif
                  endif
               endif
            enddo
         enddo
      endif
c
      call moi_pack_level_sorted(nd,nb,ilev_a,icol_a,irow_a,ipar_a,
     1    ich_a,val_a,iperx,nbmax,ltreemax,nboxes_out,nlev_out,
     2    ltree_out,itree_out,iptr_out,centers_out,boxsize_out,
     3    fvals_out,ier)
c
 900  continue
      deallocate(ilev_a,icol_a,irow_a,ipar_a,ich_a,iseed)
      deallocate(val_a,vterm,vch)
      return
      end
c
c
c
      subroutine moi_restrict_parent8(snode,v2c,vc1,vc2,vc3,vc4,
     1    nd_stride,vpar)
      implicit none
      integer nd_stride
      real *8 snode(8),v2c(8,8),vpar(64)
      real *8 vc1(nd_stride,64),vc2(nd_stride,64)
      real *8 vc3(nd_stride,64),vc4(nd_stride,64)
      real *8 wx(8),wz(8),xi,zi,tk(0:7),acc
      integer ix,iz,hx,hz,k,m,mx,mz,idx
c
      do iz = 1,8
         if (snode(iz).lt.0.0d0) then
            hz = 0
            zi = 2.0d0*snode(iz) + 1.0d0
         else
            hz = 1
            zi = 2.0d0*snode(iz) - 1.0d0
         endif
         tk(0) = 1.0d0
         tk(1) = zi
         do k = 2,7
            tk(k) = 2.0d0*zi*tk(k-1) - tk(k-2)
         enddo
         do m = 1,8
            acc = 0.0d0
            do k = 0,7
               acc = acc + tk(k)*v2c(k+1,m)
            enddo
            wz(m) = acc
         enddo
c
         do ix = 1,8
            if (snode(ix).lt.0.0d0) then
               hx = 0
               xi = 2.0d0*snode(ix) + 1.0d0
            else
               hx = 1
               xi = 2.0d0*snode(ix) - 1.0d0
            endif
            tk(0) = 1.0d0
            tk(1) = xi
            do k = 2,7
               tk(k) = 2.0d0*xi*tk(k-1) - tk(k-2)
            enddo
            do m = 1,8
               acc = 0.0d0
               do k = 0,7
                  acc = acc + tk(k)*v2c(k+1,m)
               enddo
               wx(m) = acc
            enddo
c
            acc = 0.0d0
            do mz = 1,8
               do mx = 1,8
                  idx = (mz-1)*8 + mx
                  if (hx.eq.0 .and. hz.eq.0) then
                     acc = acc + wx(mx)*wz(mz)*vc1(1,idx)
                  elseif (hx.eq.1 .and. hz.eq.0) then
                     acc = acc + wx(mx)*wz(mz)*vc2(1,idx)
                  elseif (hx.eq.0 .and. hz.eq.1) then
                     acc = acc + wx(mx)*wz(mz)*vc3(1,idx)
                  else
                     acc = acc + wx(mx)*wz(mz)*vc4(1,idx)
                  endif
               enddo
            enddo
            vpar((iz-1)*8 + ix) = acc
         enddo
      enddo
      return
      end
c
c
c
      subroutine moi_tree_eval_pt2d(nd,nboxes,nlevels,itree,iptr,
     1    centers,boxsize,fvals,x,z,uval)
      implicit none
      integer nd,nboxes,nlevels,itree(*),iptr(8)
      real *8 centers(2,*),boxsize(0:*),fvals(nd,64,*),x,z,uval(nd)
      real *8 snode(8),fejer(8),v2c(8,8),c2v(8,8)
      real *8 pchild(8,8,0:1),mwall(2,8)
      real *8 xq,zq,xi,zi,tk(0:7),wx(8),wz(8),acc,bs
      integer ib,hx,hz,c,k,m,mx,mz,idx,ind,lev
c
      call moi_cheb_tabs8(snode,fejer,v2c,c2v,pchild,mwall)
      xq = x - dble(floor(x))
      if (xq.lt.0.0d0) xq = 0.0d0
      if (xq.ge.1.0d0) xq = 1.0d0 - 1.0d-16
      zq = z
      if (zq.lt.0.0d0) zq = 0.0d0
      if (zq.gt.1.0d0) zq = 1.0d0
c
      ib = 1
 10   continue
      if (itree(iptr(4)+ib-1).eq.4) then
         hx = 0
         hz = 0
         if (xq.ge.centers(1,ib)) hx = 1
         if (zq.ge.centers(2,ib)) hz = 1
         c = 1 + hx + 2*hz
         ib = itree(iptr(5)+4*(ib-1)+c-1)
         goto 10
      endif
c
      lev = itree(iptr(2)+ib-1)
      bs = boxsize(lev)
      xi = 2.0d0*(xq - centers(1,ib))/bs
      zi = 2.0d0*(zq - centers(2,ib))/bs
      if (xi.lt.-1.0d0) xi = -1.0d0
      if (xi.gt.1.0d0) xi = 1.0d0
      if (zi.lt.-1.0d0) zi = -1.0d0
      if (zi.gt.1.0d0) zi = 1.0d0
c
      tk(0) = 1.0d0
      tk(1) = xi
      do k = 2,7
         tk(k) = 2.0d0*xi*tk(k-1) - tk(k-2)
      enddo
      do m = 1,8
         acc = 0.0d0
         do k = 0,7
            acc = acc + tk(k)*v2c(k+1,m)
         enddo
         wx(m) = acc
      enddo
c
      tk(0) = 1.0d0
      tk(1) = zi
      do k = 2,7
         tk(k) = 2.0d0*zi*tk(k-1) - tk(k-2)
      enddo
      do m = 1,8
         acc = 0.0d0
         do k = 0,7
            acc = acc + tk(k)*v2c(k+1,m)
         enddo
         wz(m) = acc
      enddo
c
      do ind = 1,nd
         acc = 0.0d0
         do mz = 1,8
            do mx = 1,8
               idx = (mz-1)*8 + mx
               acc = acc + wx(mx)*wz(mz)*fvals(ind,idx,ib)
            enddo
         enddo
         uval(ind) = acc
      enddo
      return
      end
c
c
c
      subroutine moi_tree_err2d(nd,nboxes,nlevels,itree,iptr,
     1    centers,boxsize,fvals,has_uex,uex,dpars,zpars,ipars,
     2    err_l2,err_inf,wall_res,nleaves)
      implicit none
      integer nd,nboxes,nlevels,itree(*),iptr(8),has_uex,ipars(*)
      integer nleaves
      real *8 centers(2,*),boxsize(0:*),fvals(nd,64,*),dpars(*)
      real *8 err_l2,err_inf,wall_res
      complex *16 zpars(*)
      external uex
c
      real *8 snode(8),fejer(8),v2c(8,8),c2v(8,8)
      real *8 pchild(8,8,0:1),mwall(2,8)
      real *8 bs,half,xy(2),fpt(64),wt,diff,acc
      integer ilev,ifst,ilst,ib,iz,ix,idx,ind
c
      call moi_cheb_tabs8(snode,fejer,v2c,c2v,pchild,mwall)
      err_l2 = 0.0d0
      err_inf = 0.0d0
      wall_res = 0.0d0
      nleaves = 0
c
      do ilev = 0,nlevels
         bs = boxsize(ilev)
         half = 0.5d0*bs
         ifst = itree(iptr(1)+2*ilev)
         ilst = itree(iptr(1)+2*ilev+1)
         do ib = ifst,ilst
            if (itree(iptr(4)+ib-1).eq.0) then
               nleaves = nleaves + 1
               do iz = 1,8
                  xy(2) = centers(2,ib) + half*snode(iz)
                  do ix = 1,8
                     xy(1) = centers(1,ib) + half*snode(ix)
                     if (has_uex.eq.1) then
                        call uex(nd,xy,dpars,zpars,ipars,fpt)
                     else
                        do ind = 1,nd
                           fpt(ind) = 0.0d0
                        enddo
                     endif
                     wt = 0.25d0*bs*bs*fejer(ix)*fejer(iz)
                     idx = (iz-1)*8 + ix
                     do ind = 1,nd
                        diff = dabs(fvals(ind,idx,ib) - fpt(ind))
                        err_l2 = err_l2 + wt*diff*diff
                        if (diff.gt.err_inf) err_inf = diff
                     enddo
                  enddo
               enddo
c
c              Bottom wall z = 0 residual
               if (dabs(centers(2,ib) - half).lt.1.0d-13) then
                  do ix = 1,8
                     do ind = 1,nd
                        acc = 0.0d0
                        do iz = 1,8
                           idx = (iz-1)*8 + ix
                           acc = acc + mwall(1,iz)*fvals(ind,idx,ib)
                        enddo
                        if (dabs(acc).gt.wall_res) wall_res = dabs(acc)
                     enddo
                  enddo
               endif
c              Top wall z = 1 residual
               if (dabs(centers(2,ib) + half - 1.0d0).lt.1.0d-13) then
                  do ix = 1,8
                     do ind = 1,nd
                        acc = 0.0d0
                        do iz = 1,8
                           idx = (iz-1)*8 + ix
                           acc = acc + mwall(2,iz)*fvals(ind,idx,ib)
                        enddo
                        if (dabs(acc).gt.wall_res) wall_res = dabs(acc)
                     enddo
                  enddo
               endif
            endif
         enddo
      enddo
      err_l2 = dsqrt(err_l2)
      return
      end
c
c
c
      subroutine moi_tree_copy2d(nd,nboxes_in,nlev_in,ltree_in,
     1    itree_in,iptr_in,centers_in,boxsize_in,fvals_in,
     2    nboxes_out,nlev_out,ltree_out,itree_out,iptr_out,
     3    centers_out,boxsize_out,fvals_out)
      implicit none
      integer nd,nboxes_in,nlev_in,ltree_in,itree_in(*),iptr_in(8)
      integer nboxes_out,nlev_out,ltree_out,itree_out(*),iptr_out(8)
      real *8 centers_in(2,*),boxsize_in(0:*),fvals_in(nd,64,*)
      real *8 centers_out(2,*),boxsize_out(0:*),fvals_out(nd,64,*)
      integer i,j,k
c
      nboxes_out = nboxes_in
      nlev_out = nlev_in
      ltree_out = ltree_in
      do i = 1,8
         iptr_out(i) = iptr_in(i)
      enddo
      do i = 1,ltree_in
         itree_out(i) = itree_in(i)
      enddo
      do i = 0,nlev_in
         boxsize_out(i) = boxsize_in(i)
      enddo
      do i = 1,nboxes_in
         centers_out(1,i) = centers_in(1,i)
         centers_out(2,i) = centers_in(2,i)
         do j = 1,64
            do k = 1,nd
               fvals_out(k,j,i) = fvals_in(k,j,i)
            enddo
         enddo
      enddo
      return
      end
