!
!     CalculiX - A 3-dimensional finite element program
!     UB (2D elastic beam) prototype, v2 (with rotation transform)
!
!     computation of the element matrix for user element type UB
!     (2-node, 2D linear elastic beam, active dof: 1(u), 2(v), 6(rz)
!     only) -- built to test whether two *USER ELEMENT-path components
!     (UB + HINGE2/UH) combine correctly, sidestepping the B31 native
!     "expand to solid + MPC" assembly path that HINGE2's Test03 got
!     stuck on (see PROJECT_STATUS.md / UB_彈性樑元素_開發規劃_v1.md).
!
!     property card, via *BEAM SECTION ... SECTION=GENERAL (reusing
!     the U1 property-parsing path, see beamgeneralsections.f):
!       prop(index+1) = E  (elastic modulus)
!       prop(index+2) = A  (cross-sectional area)
!       prop(index+3) = I  (second moment of area, bending about local z)
!
!     DESIGN DECISION (A案, agreed with user): E is read from prop,
!     NOT from the *ELASTIC material card via materialdata_me (unlike
!     e_c3d_u1.f). This keeps the dispatch-layer signature identical
!     to e_c3d_uh.f's minimal interface. A *MATERIAL card with an
!     *ELASTIC entry is still required by CalculiX .inp syntax but its
!     numeric value is NOT used by this element -- documented here to
!     avoid confusing a future reader/session. Migrating E to the real
!     material system (materialdata_me) is deferred to when UB needs
!     to support *PLASTIC or other nonlinear material behavior.
!
!     LIMITATIONS OF THIS PROTOTYPE (not production-ready):
!       - linear elastic only
!       - 2D only: active dof are global 1(u),2(v),6(rotation about z);
!         dof 3,4,5 (w,rx,ry) are left with zero stiffness -- the .inp
!         must constrain them explicitly (out-of-plane) or the system
!         is singular
!       - 2D rotation transform IS implemented (v2): the beam's local
!         axial/transverse directions are rotated into the shared
!         global X-Y frame based on the node-to-node direction cosines
!         (c,s). Valid for any beam orientation within the X-Y plane.
!         Rotation about z (theta_z, dof 6) is invariant under this
!         transform since local and global share the same z-axis --
!         only u,v are rotated. A true 3D transform (arbitrary axis +
!         cross-section orientation vector) is a separate, larger step
!         deferred to a later version.
!       - no mass matrix, no buckling, no rhs/internal-force path for
!         nonlinear iteration (stiffness-only, valid for a single
!         linear *STATIC step)
!
      subroutine e_c3d_ub(co,kon,ipkon,nelem,mi,ielprop,prop,s,ff,
     &  stiffness,buckling,rhsi,mass)
!
      implicit none
!
      integer nelem,mi(*),ielprop(*),ipkon(*),kon(*),index,indexe,
     &  konl(2),p,q,r,stiffness,buckling,rhsi,mass(*),idx(6)
!
      real*8 s(60,60),ff(60),prop(*),co(3,*),e,a,binert,dx,dy,dl,
     &  eal,c1,c2,c3,k(6,6),c,sn,t(6,6),ktmp(6,6),kg(6,6)
!
!     zero the local matrix / rhs (12 local dof: 6 per node x 2 nodes)
!
      do p=1,12
        ff(p)=0.d0
        do q=1,12
          s(p,q)=0.d0
        enddo
      enddo
!
      if((stiffness.eq.1).and.(buckling.eq.0)) then
!
        indexe=ipkon(nelem)
        konl(1)=kon(indexe+1)
        konl(2)=kon(indexe+2)
!
        dx=co(1,konl(2))-co(1,konl(1))
        dy=co(2,konl(2))-co(2,konl(1))
        dl=dsqrt(dx*dx+dy*dy)
!
        if(dl.le.0.d0) then
          write(*,*) '*ERROR in e_c3d_ub.f: zero-length element',
     &      nelem
          call exit(201)
        endif
!
!       direction cosines of the local x-axis (node1->node2) in the
!       global X-Y plane
!
        c=dx/dl
        sn=dy/dl
!
        index=ielprop(nelem)
        e=prop(index+1)
        a=prop(index+2)
        binert=prop(index+3)
!
!       standard 2D elastic beam LOCAL stiffness matrix, dof order
!       per node: (u, v, theta_z) -- see UB_彈性樑元素_開發規劃_v1.md 1節
!
        eal=e*a/dl
        c1=e*binert/(dl*dl*dl)
        c2=e*binert/(dl*dl)
        c3=e*binert/dl
!
        do p=1,6
          do q=1,6
            k(p,q)=0.d0
          enddo
        enddo
!
        k(1,1)=eal
        k(1,4)=-eal
        k(4,1)=-eal
        k(4,4)=eal
!
        k(2,2)=12.d0*c1
        k(2,3)=6.d0*c2
        k(2,5)=-12.d0*c1
        k(2,6)=6.d0*c2
!
        k(3,2)=6.d0*c2
        k(3,3)=4.d0*c3
        k(3,5)=-6.d0*c2
        k(3,6)=2.d0*c3
!
        k(5,2)=-12.d0*c1
        k(5,3)=-6.d0*c2
        k(5,5)=12.d0*c1
        k(5,6)=-6.d0*c2
!
        k(6,2)=6.d0*c2
        k(6,3)=2.d0*c3
        k(6,5)=-6.d0*c2
        k(6,6)=4.d0*c3
!
!       rotation transform: local = T * global, T is block-diagonal
!       with two 3x3 rotation blocks (one per node); theta_z (row/col
!       3 and 6 of each block) is untouched since local and global
!       share the same z-axis in this 2D prototype
!
        do p=1,6
          do q=1,6
            t(p,q)=0.d0
          enddo
        enddo
        t(1,1)=c
        t(1,2)=sn
        t(2,1)=-sn
        t(2,2)=c
        t(3,3)=1.d0
        t(4,4)=c
        t(4,5)=sn
        t(5,4)=-sn
        t(5,5)=c
        t(6,6)=1.d0
!
!       kg = T^T * k * T  (global-frame 6x6 stiffness matrix)
!
        do p=1,6
          do q=1,6
            ktmp(p,q)=0.d0
            do r=1,6
              ktmp(p,q)=ktmp(p,q)+t(r,p)*k(r,q)
            enddo
          enddo
        enddo
!
        do p=1,6
          do q=1,6
            kg(p,q)=0.d0
            do r=1,6
              kg(p,q)=kg(p,q)+ktmp(p,r)*t(r,q)
            enddo
          enddo
        enddo
!
!       embed the physical (u,v,theta_z) x 2 nodes matrix into the
!       12x12 local array at global dof slots 1,2,6 (node1) and
!       7,8,12 (node2) -- same "sparse embed" pattern e_c3d_uh.f
!       uses for its single active dof
!
        idx(1)=1
        idx(2)=2
        idx(3)=6
        idx(4)=7
        idx(5)=8
        idx(6)=12
!
        do p=1,6
          do q=1,6
            s(idx(p),idx(q))=kg(p,q)
          enddo
        enddo
!
      endif
!
      return
      end
