!
!     CalculiX - A 3-dimensional finite element program
!     HINGE2 (UH) minimal prototype
!
!     computation of the element matrix for user element type UH
!     (2-node rotational hinge, linear elastic, dof 6 (rotation about
!     local/global z) only) -- proof-of-concept for a lumped plastic
!     hinge element, bypassing the SPRING2 rotational-DOF limitation
!     diagnosed via mafillsm.f (ndof hardcoded to 3 for ES* elements)
!     and springstiff_n2f.f (stiffness assembly loops hardcoded to
!     do i=1,3 / do j=1,3, no rotational-DOF code path exists there).
!
!     property card, via *BEAM SECTION ... SECTION=GENERAL (reusing
!     the U1 property-parsing path, see beamgeneralsections.f):
!       prop(index+1) = k_theta  (rotational stiffness, M = k_theta * dtheta)
!
!     LIMITATIONS OF THIS PROTOTYPE (not production-ready):
!       - linear elastic only (no *PLASTIC table lookup yet)
!       - only DOF 6 (global Z rotation) is active; 4,5 left at zero
!         stiffness (fine for the 2D portal frame use case, NOT
!         general 3D)
!       - no mass matrix, no buckling, no rhs/internal-force path for
!         nonlinear iteration (stiffness-only, valid for a single
!         linear *STATIC step) -- nonlinear iterative call timing not
!         yet verified, see handoff doc section 3 item 6
!       - no orientation transformation (assumes global axes already
!         aligned with the hinge's natural rotation axis)
!
      subroutine e_c3d_uh(s,ff,nelem,mi,ielprop,prop,stiffness,
     &  buckling,rhsi,mass)
!
      implicit none
!
      integer nelem,mi(*),ielprop(*),index,stiffness,buckling,
     &  rhsi,mass(*),i,j
!
      real*8 s(60,60),ff(60),prop(*),ktheta
!
!     rotational stiffness, read from the property card (single
!     source of truth -- resultsmech_uh.f reads the same prop array
!     the same way, no more duplicated hardcoded constants)
!
      index=ielprop(nelem)
      ktheta=prop(index+1)
!
!     zero the local matrix / rhs (12 local dof: 6 per node x 2 nodes)
!
      do i=1,12
        ff(i)=0.d0
        do j=1,12
          s(i,j)=0.d0
        enddo
      enddo
!
      if((stiffness.eq.1).and.(buckling.eq.0)) then
!
!       local dof 6  = node 1, rotation about z  (global dof 6)
!       local dof 12 = node 2, rotation about z  (global dof 6)
!
!       M = ktheta * (theta_2 - theta_1)   ->  standard 1D spring
!       stiffness pattern between the two rotational dof
!
        s(6,6)   =  ktheta
        s(12,12) =  ktheta
        s(6,12)  = -ktheta
        s(12,6)  = -ktheta
!
      endif
!
      return
      end
