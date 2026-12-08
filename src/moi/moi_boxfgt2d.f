c
c     ------------------------------------------------------------------
c     moi_boxfgt2d.f
c
c     2D Mixed-BC (x-periodic, z=0,1 zero-Dirichlet) and Doubly-Periodic
c     Adaptive MOI-BoxFGT Heat Semigroup Propagator on [0,1]^2:
c
c       u(x,z) = (1 / (pi * delta)) * int G_mix(x,z; y,w; delta) f(y,w)
c
c     where delta = 4 * d * dt > 0, discretized on level-restricted
c     8x8 Chebyshev quadtrees using standard boxfgt flat tree arrays.
c
c     Routes (iroute):
c       1 : Full 4-quadrant MOI on [0,2]^2 via boxfgt
c       2 : Target-clipped 1-quadrant MOI on [0,2]^2 via boxfgt_target
c       3 : Doubly periodic unit square [0,1)^2 via boxfgt
c
c     Language subset: fixed-form Fortran 77 + local allocatable arrays.
c     Zero modules, zero derived types, zero external dependencies.
c     ------------------------------------------------------------------
c
      subroutine moi_boxfgt2d(nd,delta,eps,iroute,nadd,ifclamp,
     1    nboxes_in,nlev_in,itree_in,iptr_in,centers_in,boxsize_in,
     2    fvals_in,nbmax_out,ltreemax_out,nboxes_out,nlev_out,
     3    ltree_out,itree_out,iptr_out,centers_out,boxsize_out,
     4    pot_out,timeinfo,ier)
      implicit none
      integer nd,iroute,nadd,ifclamp,nboxes_in,nlev_in
      integer itree_in(*),iptr_in(8),nbmax_out,ltreemax_out
      integer nboxes_out,nlev_out,ltree_out,itree_out(*),iptr_out(8)
      integer ier
      real *8 delta,eps,centers_in(2,*),boxsize_in(0:*)
      real *8 fvals_in(nd,64,*)
      real *8 centers_out(2,*),boxsize_out(0:*),pot_out(nd,64,*)
      real *8 timeinfo(*)
c
      integer ip_ext(8),last_ext,nlev_ext0,nb_ext0,cap_ext,lt_ext
      integer ifnewtree,actual,e_root,ilev,ifst,ilst,nqlev,q,ib,e
      integer ipar_p,c,cp,iz,ix,idx_dst,idx_src,ind,j,k,l_p,idx_p
      integer iper_coll,io_st,iexp_max,iexp_m
      integer idim2,ipoly1,iper1,nord8,npb64,ifpgh1,ntarg0,ifpght0
      real *8 sizes_ext(0:25),pi,inv_norm,cx,cz,bs,half,wt
      real *8 tdum(2),times_loc(100),l2_max,amp2,sc
      real *8 snode(8),fejer(8),v2c(8,8),c2v(8,8)
      real *8 pchild(8,8,0:1),mwall(2,8)
c
      integer, allocatable :: emap(:,:),it_ext(:),itarg(:),iphys(:)
      real *8, allocatable :: cent_ext(:,:),fv_ext(:,:,:)
      real *8, allocatable :: pot_ext(:,:,:),ch_sc(:),inv_sc(:)
      real *8, allocatable :: ch_l2(:),gdum(:),hdum(:)
c
      ier = 0
      if (nd.lt.1 .or. delta.le.0.0d0 .or. eps.lt.1.0d-15 .or.
     1    eps.ge.1.0d0 .or. nadd.lt.0) then
         ier = 1
         return
      endif
      if (iroute.lt.1 .or. iroute.gt.3) then
         ier = 1
         return
      endif
      if (nboxes_in.lt.1 .or. nlev_in.lt.0) then
         ier = 1
         return
      endif
c
      pi = 4.0d0*datan(1.0d0)
      inv_norm = 1.0d0/(pi*delta)
      call moi_cheb_tabs8(snode,fejer,v2c,c2v,pchild,mwall)
c
c     Multi-channel power-of-two equilibration (0-ULP mantissa exact)
      allocate(ch_sc(nd),inv_sc(nd),ch_l2(nd),gdum(2*nd),hdum(3*nd))
      do ind = 1,2*nd
         gdum(ind) = 0.0d0
      enddo
      do ind = 1,3*nd
         hdum(ind) = 0.0d0
      enddo
      do ind = 1,nd
         ch_sc(ind) = 1.0d0
         inv_sc(ind) = 1.0d0
         ch_l2(ind) = 0.0d0
      enddo
      if (nd.gt.1) then
         l2_max = 0.0d0
         do ind = 1,nd
            amp2 = 0.0d0
            do ilev = 0,nlev_in
               bs = boxsize_in(ilev)
               ifst = itree_in(iptr_in(1)+2*ilev)
               ilst = itree_in(iptr_in(1)+2*ilev+1)
               do ib = ifst,ilst
                  if (itree_in(iptr_in(4)+ib-1).eq.0) then
                     do iz = 1,8
                        do ix = 1,8
                           wt = 0.25d0*bs*bs*fejer(ix)*fejer(iz)
                           j = (iz-1)*8 + ix
                           amp2 = amp2 + wt*fvals_in(ind,j,ib)**2
                        enddo
                     enddo
                  endif
               enddo
            enddo
            ch_l2(ind) = dsqrt(amp2)
            if (ch_l2(ind).gt.l2_max) l2_max = ch_l2(ind)
         enddo
         if (l2_max.gt.0.0d0) then
            iexp_max = nint(dlog(l2_max)/dlog(2.0d0))
            do ind = 1,nd
               if (ch_l2(ind).gt.0.0d0) then
                  iexp_m = nint(dlog(ch_l2(ind))/dlog(2.0d0))
                  if (iexp_max - iexp_m.gt.900) then
                     iexp_m = iexp_max - 900
                  endif
                  if (iexp_max - iexp_m.lt.-900) then
                     iexp_m = iexp_max + 900
                  endif
                  ch_sc(ind) = 2.0d0**(iexp_max - iexp_m)
                  inv_sc(ind) = 2.0d0**(iexp_m - iexp_max)
               endif
            enddo
         endif
      endif
c
      if (iroute.eq.3) then
         nb_ext0 = nboxes_in
         nlev_ext0 = nlev_in
      else
         nb_ext0 = 1 + 4*nboxes_in
         nlev_ext0 = nlev_in + 1
      endif
      last_ext = nlev_ext0 + nadd
      if (last_ext.gt.19) then
         ier = 1
         deallocate(ch_sc,inv_sc,ch_l2)
         return
      endif
c
      if (last_ext.le.8) then
         cap_ext = (4**(last_ext+1) - 1)/3
      else
         cap_ext = max(16*nb_ext0 + 4096, 131072)
      endif
      cap_ext = max(cap_ext, nb_ext0 + 64)
      call moi_iptr_pack(last_ext,cap_ext,ip_ext,lt_ext)
c
      allocate(emap(0:3,nboxes_in),it_ext(lt_ext),itarg(cap_ext),
     1    iphys(cap_ext),cent_ext(2,cap_ext),fv_ext(nd,64,cap_ext),
     2    pot_ext(nd,64,cap_ext),stat=io_st)
      if (io_st.ne.0) then
         ier = 2
         deallocate(ch_sc,inv_sc,ch_l2,gdum,hdum)
         return
      endif
c
      do k = 1,ip_ext(6)-1
         it_ext(k) = -1
      enddo
      do k = ip_ext(6),lt_ext
         it_ext(k) = 0
      enddo
      do e = 1,cap_ext
         itarg(e) = 0
      enddo
c
      if (iroute.eq.3) then
c        Doubly periodic [0,1)^2 direct packing
         sizes_ext(0) = 1.0d0
         do ilev = 1,last_ext
            sizes_ext(ilev) = 0.5d0*sizes_ext(ilev-1)
         enddo
         do ilev = 0,nlev_in
            it_ext(2*ilev+1) = itree_in(iptr_in(1)+2*ilev)
            it_ext(2*ilev+2) = itree_in(iptr_in(1)+2*ilev+1)
         enddo
         do ilev = nlev_in+1,last_ext
            it_ext(2*ilev+1) = nb_ext0 + 1
            it_ext(2*ilev+2) = nb_ext0
         enddo
         do e = 1,nboxes_in
            cent_ext(1,e) = centers_in(1,e)
            cent_ext(2,e) = centers_in(2,e)
            it_ext(ip_ext(2)+e-1) = itree_in(iptr_in(2)+e-1)
            it_ext(ip_ext(3)+e-1) = itree_in(iptr_in(3)+e-1)
            it_ext(ip_ext(4)+e-1) = itree_in(iptr_in(4)+e-1)
            if (itree_in(iptr_in(4)+e-1).eq.4) then
               do c = 1,4
                  it_ext(ip_ext(5)+4*(e-1)+c-1) =
     1               itree_in(iptr_in(5)+4*(e-1)+c-1)
               enddo
               do j = 1,64
                  do ind = 1,nd
                     fv_ext(ind,j,e) = 0.0d0
                  enddo
               enddo
            else
               do j = 1,64
                  do ind = 1,nd
                     fv_ext(ind,j,e) = ch_sc(ind)*fvals_in(ind,j,e)
                  enddo
               enddo
            endif
            do j = 1,64
               do ind = 1,nd
                  pot_ext(ind,j,e) = 0.0d0
               enddo
            enddo
         enddo
      else
c        4-quadrant MOI odd-reflection packing on [0,2]^2
         sizes_ext(0) = 2.0d0
         do ilev = 1,last_ext
            sizes_ext(ilev) = 0.5d0*sizes_ext(ilev-1)
         enddo
c        Root box e = 1 covering [0,2]^2
         it_ext(1) = 1
         it_ext(2) = 1
         cent_ext(1,1) = 1.0d0
         cent_ext(2,1) = 1.0d0
         it_ext(ip_ext(2)) = 0
         it_ext(ip_ext(3)) = -1
         it_ext(ip_ext(4)) = 4
         itarg(1) = 1
         do j = 1,64
            do ind = 1,nd
               fv_ext(ind,j,1) = 0.0d0
               pot_ext(ind,j,1) = 0.0d0
            enddo
         enddo
c
         e = 1
         do l_p = 0,nlev_in
            ifst = itree_in(iptr_in(1)+2*l_p)
            ilst = itree_in(iptr_in(1)+2*l_p+1)
            nqlev = ilst - ifst + 1
            ilev = l_p + 1
            if (nqlev.le.0) then
               it_ext(2*ilev+1) = e + 1
               it_ext(2*ilev+2) = e
            else
               it_ext(2*ilev+1) = e + 1
               do q = 0,3
                  do ib = ifst,ilst
                     e = e + 1
                     emap(q,ib) = e
                     cx = centers_in(1,ib)
                     cz = centers_in(2,ib)
                     if (mod(q,2).eq.1) cx = cx + 1.0d0
                     if (q.ge.2) cz = 2.0d0 - cz
                     cent_ext(1,e) = cx
                     cent_ext(2,e) = cz
                     it_ext(ip_ext(2)+e-1) = ilev
                     if (q.eq.0) itarg(e) = 1
                     if (itree_in(iptr_in(4)+ib-1).eq.0) then
                        it_ext(ip_ext(4)+e-1) = 0
                        if (q.ge.2) then
                           do iz = 1,8
                              do ix = 1,8
                                 idx_dst = (iz-1)*8 + ix
                                 idx_src = (8-iz)*8 + ix
                                 do ind = 1,nd
                                    sc = -ch_sc(ind)
                                    fv_ext(ind,idx_dst,e) =
     1                                 sc*fvals_in(ind,idx_src,ib)
                                 enddo
                              enddo
                           enddo
                        else
                           do j = 1,64
                              do ind = 1,nd
                                 fv_ext(ind,j,e) =
     1                              ch_sc(ind)*fvals_in(ind,j,ib)
                              enddo
                           enddo
                        endif
                     else
                        it_ext(ip_ext(4)+e-1) = 4
                        do j = 1,64
                           do ind = 1,nd
                              fv_ext(ind,j,e) = 0.0d0
                           enddo
                        enddo
                     endif
                     do j = 1,64
                        do ind = 1,nd
                           pot_ext(ind,j,e) = 0.0d0
                        enddo
                     enddo
                  enddo
               enddo
               it_ext(2*ilev+2) = e
            endif
         enddo
c
         do ilev = nlev_ext0+1,last_ext
            it_ext(2*ilev+1) = nb_ext0 + 1
            it_ext(2*ilev+2) = nb_ext0
         enddo
c
c        Link extended parents and children
         do l_p = 0,nlev_in
            ifst = itree_in(iptr_in(1)+2*l_p)
            ilst = itree_in(iptr_in(1)+2*l_p+1)
            do q = 0,3
               do ib = ifst,ilst
                  e = emap(q,ib)
                  ipar_p = itree_in(iptr_in(3)+ib-1)
                  if (ipar_p.le.0) then
                     it_ext(ip_ext(3)+e-1) = 1
                     it_ext(ip_ext(5)+q) = e
                  else
                     it_ext(ip_ext(3)+e-1) = emap(q,ipar_p)
                  endif
                  if (itree_in(iptr_in(4)+ib-1).eq.4) then
                     do c = 1,4
                        cp = c
                        if (q.ge.2) cp = ieor(c-1,2) + 1
                        k = itree_in(iptr_in(5)+4*(ib-1)+cp-1)
                        it_ext(ip_ext(5)+4*(e-1)+c-1) = emap(q,k)
                     enddo
                  endif
               enddo
            enddo
         enddo
      endif
c
c     Invoke BoxFGT or target-clipped BoxFGT
      do k = 1,100
         times_loc(k) = 0.0d0
      enddo
      tdum(1) = 0.0d0
      tdum(2) = 0.0d0
      if (ifclamp.eq.1) then
         ifnewtree = 2
         if (iroute.ne.2 .and. nadd.eq.0) ifnewtree = 0
      else
         ifnewtree = 1
      endif
c
      idim2 = 2
      ipoly1 = 1
      iper1 = 1
      nord8 = 8
      npb64 = 64
      ifpgh1 = 1
      ntarg0 = 0
      ifpght0 = 0
      if (iroute.eq.2) then
         call boxfgt_target(nd,idim2,delta,eps,ipoly1,iper1,nord8,
     1       npb64,cap_ext,last_ext,lt_ext,it_ext,ip_ext,cent_ext,
     2       sizes_ext,fv_ext,ifpgh1,pot_ext,gdum,hdum,ifnewtree,
     3       ntarg0,tdum,ifpght0,tdum,tdum,tdum,times_loc,itarg)
      else
         if (ifnewtree.eq.2) ifnewtree = 1
         call boxfgt(nd,idim2,delta,eps,ipoly1,iper1,nord8,npb64,
     1       cap_ext,last_ext,lt_ext,it_ext,ip_ext,cent_ext,sizes_ext,
     2       fv_ext,ifpgh1,pot_ext,gdum,hdum,ifnewtree,ntarg0,tdum,
     3       ifpght0,tdum,tdum,tdum,times_loc)
      endif
      do k = 1,15
         timeinfo(k) = times_loc(k)
      enddo
c
      if (ifnewtree.eq.-2) then
         ier = 2
         goto 900
      endif
      if (ifnewtree.lt.0) then
         ier = 3
         goto 900
      endif
c
      actual = it_ext(2*last_ext + 2)
      if (actual.lt.1 .or. actual.gt.cap_ext) then
         ier = 3
         goto 900
      endif
c
c     Extract physical [0,1]^2 output tree in level-sorted order
      do e = 1,actual
         iphys(e) = 0
      enddo
      e_root = 1
      if (iroute.ne.3) e_root = it_ext(ip_ext(5))
      if (e_root.lt.1 .or. e_root.gt.actual) then
         ier = 3
         goto 900
      endif
      iphys(e_root) = 1
      idx_p = 0
      nlev_out = 0
c
      if (iroute.eq.3) then
         do ilev = 0,last_ext
            ifst = it_ext(2*ilev+1)
            ilst = it_ext(2*ilev+2)
            do e = ifst,ilst
               if (iphys(e).gt.0) then
                  idx_p = idx_p + 1
                  iphys(e) = idx_p
                  if (ilev.gt.nlev_out) nlev_out = ilev
                  if (it_ext(ip_ext(4)+e-1).eq.4) then
                     do c = 1,4
                        k = it_ext(ip_ext(5)+4*(e-1)+c-1)
                        iphys(k) = 1
                     enddo
                  endif
               endif
            enddo
         enddo
      else
         do ilev = 1,last_ext
            ifst = it_ext(2*ilev+1)
            ilst = it_ext(2*ilev+2)
            do e = ifst,ilst
               if (iphys(e).gt.0) then
                  idx_p = idx_p + 1
                  iphys(e) = idx_p
                  if (ilev - 1.gt.nlev_out) nlev_out = ilev - 1
                  if (it_ext(ip_ext(4)+e-1).eq.4) then
                     do c = 1,4
                        k = it_ext(ip_ext(5)+4*(e-1)+c-1)
                        iphys(k) = 1
                     enddo
                  endif
               endif
            enddo
         enddo
      endif
c
      nboxes_out = idx_p
      call moi_iptr_pack(nlev_out,nboxes_out,iptr_out,ltree_out)
      if (nboxes_out.gt.nbmax_out .or. ltree_out.gt.ltreemax_out) then
         ier = 2
         goto 900
      endif
c
      do k = 1,ltree_out
         itree_out(k) = 0
      enddo
      do l_p = 0,nlev_out
         boxsize_out(l_p) = 1.0d0/(2.0d0**l_p)
         ilev = l_p
         if (iroute.ne.3) ilev = l_p + 1
         ifst = it_ext(2*ilev+1)
         ilst = it_ext(2*ilev+2)
         itree_out(iptr_out(1)+2*l_p) = nboxes_out + 1
         itree_out(iptr_out(1)+2*l_p+1) = 0
         do e = ifst,ilst
            idx_p = iphys(e)
            if (idx_p.gt.0) then
               if (idx_p.lt.itree_out(iptr_out(1)+2*l_p)) then
                  itree_out(iptr_out(1)+2*l_p) = idx_p
               endif
               if (idx_p.gt.itree_out(iptr_out(1)+2*l_p+1)) then
                  itree_out(iptr_out(1)+2*l_p+1) = idx_p
               endif
               centers_out(1,idx_p) = cent_ext(1,e)
               centers_out(2,idx_p) = cent_ext(2,e)
               itree_out(iptr_out(2)+idx_p-1) = l_p
               if (e.eq.e_root) then
                  itree_out(iptr_out(3)+idx_p-1) = -1
               else
                  k = it_ext(ip_ext(3)+e-1)
                  itree_out(iptr_out(3)+idx_p-1) = iphys(k)
               endif
               if (it_ext(ip_ext(4)+e-1).eq.0) then
                  itree_out(iptr_out(4)+idx_p-1) = 0
                  do c = 1,4
                     itree_out(iptr_out(5)+4*(idx_p-1)+c-1) = -1
                  enddo
                  do ind = 1,nd
                     sc = inv_norm*inv_sc(ind)
                     do j = 1,64
                        pot_out(ind,j,idx_p) = sc*pot_ext(ind,j,e)
                     enddo
                  enddo
               else
                  itree_out(iptr_out(4)+idx_p-1) = 4
                  do c = 1,4
                     k = it_ext(ip_ext(5)+4*(e-1)+c-1)
                     itree_out(iptr_out(5)+4*(idx_p-1)+c-1) = iphys(k)
                  enddo
                  do j = 1,64
                     do ind = 1,nd
                        pot_out(ind,j,idx_p) = 0.0d0
                     enddo
                  enddo
               endif
            endif
         enddo
      enddo
c
      iper_coll = 0
      if (iroute.eq.3) iper_coll = 1
      call computecoll(2,nlev_out,nboxes_out,itree_out(iptr_out(1)),
     1    boxsize_out,centers_out,itree_out(iptr_out(3)),
     2    itree_out(iptr_out(4)),itree_out(iptr_out(5)),
     3    iper_coll,itree_out(iptr_out(6)),itree_out(iptr_out(7)))
c
 900  continue
      deallocate(emap,it_ext,itarg,iphys,cent_ext,fv_ext,pot_ext)
      deallocate(ch_sc,inv_sc,ch_l2,gdum,hdum)
      return
      end
