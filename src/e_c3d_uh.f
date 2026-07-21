!
!     CalculiX - A 3-dimensional finite element program
!     HINGE2 (UH) prototype, v3 (nonlinear M-theta + rigid translation)
!
!     computation of the TANGENT element matrix for user element type
!     UH (2-node hinge). Two independent stiffness contributions:
!       dof 1,2 (translation x,y): large rigid-ish linear stiffness
!         k_big, ALWAYS active -- this is what lets the hinge sit at
!         a non-ground joint (e.g. a column top / beam-column joint)
!         and still tie that joint's translations together, exactly
!         like OpenSeesPy's zeroLength 'BIG' material on dir 1,2 in
!         portal_pushover.py. At a GROUND hinge (node1 coincident with
!         a fixed support), k_big is redundant with *BOUNDARY fixing
!         the translations directly -- either is fine there, but
!         k_big is REQUIRED at any non-ground (flexible-joint) hinge.
!       dof 6 (rotation z): nonlinear elastic-perfectly-plastic, see
!         below.
!
!     property card, via *BEAM SECTION ... SECTION=GENERAL (reusing
!     the U1 property-parsing path, see beamgeneralsections.f):
!       prop(index+1) = k_theta  (elastic rotational stiffness)
!       prop(index+2) = Mp       (plastic moment capacity)
!       prop(index+3) = k_big    (translational rigid stiffness;
!                                 0 is valid -- e.g. a ground hinge
!                                 relying on *BOUNDARY instead. All
!                                 pre-existing test .inp files have
!                                 this slot at 0 already, so this is
!                                 backward compatible.)
!
!     DESIGN DECISION (agreed with user): elastic-perfectly-plastic
!     M-theta is implemented WITHOUT any persisted state variable
!     (no yield-history flag saved across increments). This is
!     mathematically exact ONLY for monotonically increasing |dtheta|
!     (e.g. a displacement-controlled pushover that never reverses) --
!     under monotonic loading, M=sign(dtheta)*min(ktheta*|dtheta|,Mp)
!     is identical to a true incremental-plasticity return-mapping
!     result, because the material never needs to "remember" a past
!     yield point to know whether it should elastically unload.
!     THIS ELEMENT WILL SILENTLY GIVE WRONG ANSWERS under cyclic or
!     reversing loading -- deliberately out of scope here.
!
!     current rotations/translations are read from vold (the current
!     Newton-Raphson iterate, NOT the last-converged-increment value)
!     -- confirmed by checking how e_c3d.f/springstiff_n2f.f use vold
!     for their own nonlinear tangent stiffness.
!
!     post-yield rotational tangent stiffness is set to a small
!     residual (1e-6*ktheta), NOT true zero -- purely for numerical
!     conditioning, NOT a physical hardening modulus. The ACTUAL
!     internal moment (used for the residual / RF output) is computed
!     separately in resultsmech_uh.f using the exact clamped formula.
!
!     LIMITATIONS OF THIS PROTOTYPE (not production-ready):
!       - monotonic loading only (see above)
!       - only dof 1,2,6 active; 3,4,5 left at zero stiffness (fine
!         for the 2D portal frame use case, NOT general 3D)
!       - translation (dof1,2) is linear-rigid only, no capacity limit
!         (matches OpenSeesPy's BIG-stiffness zeroLength approach --
!         it is a numerical device, not a modeled physical DOF)
!       - no mass matrix, no buckling
!       - no orientation transformation (assumes global axes already
!         aligned with the hinge's natural rotation axis)
!
      subroutine e_c3d_uh(s,ff,nelem,mi,ielprop,prop,stiffness,
     &  buckling,rhsi,mass,kon,ipkon,vold)
!
      implicit none
!
      integer nelem,mi(*),ielprop(*),index,stiffness,buckling,
     &  rhsi,mass(*),i,j,kon(*),ipkon(*),indexe,node1,node2
!
      real*8 s(60,60),ff(60),prop(*),ktheta,mp,kbig,vold(0:mi(2),*),
     &  dtheta,mtrial,ktan
!
!     properties, read from the property card (single source of
!     truth -- resultsmech_uh.f reads the same prop array the same
!     way, no duplicated constants)
!
      index=ielprop(nelem)
      ktheta=prop(index+1)
      mp=prop(index+2)
      kbig=prop(index+3)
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
        indexe=ipkon(nelem)
        node1=kon(indexe+1)
        node2=kon(indexe+2)
!
!       translation x,y: linear rigid-ish stiffness, always active
!
        s(1,1)  =  kbig
        s(7,7)  =  kbig
        s(1,7)  = -kbig
        s(7,1)  = -kbig
!
        s(2,2)  =  kbig
        s(8,8)  =  kbig
        s(2,8)  = -kbig
        s(8,2)  = -kbig
!
!       rotation z: nonlinear elastic-perfectly-plastic tangent
!
        dtheta=vold(6,node2)-vold(6,node1)
        mtrial=ktheta*dtheta
!
        if(dabs(mtrial).le.mp) then
          ktan=ktheta
        else
          ktan=1.d-6*ktheta
        endif
!
        s(6,6)   =  ktan
        s(12,12) =  ktan
        s(6,12)  = -ktan
        s(12,6)  = -ktan
!
      endif
!
      return
      end
