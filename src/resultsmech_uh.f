!
!     CalculiX - A 3-dimensional finite element program
!     HINGE2 (UH) prototype, v3 (nonlinear M-theta + rigid translation)
!
!     computes the ACTUAL internal force/moment for user element type
!     UH from the current nodal displacements (v = current
!     converged/trial displacement, same array all other
!     resultsmech_*.f routines use), and accumulates into fn.
!
!     translation (dof1,2): linear, f = k_big * (u2-u1)  -- matches
!     the rigid-ish stiffness in e_c3d_uh.f exactly, no capacity
!     limit (numerical device, not a modeled physical DOF).
!
!     rotation (dof6): M = sign(dtheta) * min(ktheta*|dtheta|, Mp) --
!     exact for monotonic loading only, see e_c3d_uh.f header.
!
!     properties (ktheta, Mp, k_big) read from the same prop() array
!     as e_c3d_uh.f (single source of truth).
!
      subroutine resultsmech_uh(nelem,mi,ipkon,kon,v,fn,ielprop,prop)
!
      implicit none
!
      integer nelem,mi(*),ipkon(*),kon(*),indexe,index,node1,node2,
     &  ielprop(*)
!
      real*8 v(0:mi(2),*),fn(0:mi(2),*),prop(*),ktheta,mp,kbig,
     &  theta1,theta2,dtheta,mtrial,mom,fx,fy
!
      index=ielprop(nelem)
      ktheta=prop(index+1)
      mp=prop(index+2)
      kbig=prop(index+3)
!
      indexe=ipkon(nelem)
      node1=kon(indexe+1)
      node2=kon(indexe+2)
!
!     translation x,y (linear, no capacity limit)
!
      fx=kbig*(v(1,node2)-v(1,node1))
      fy=kbig*(v(2,node2)-v(2,node1))
!
      fn(1,node1)=fn(1,node1)-fx
      fn(1,node2)=fn(1,node2)+fx
      fn(2,node1)=fn(2,node1)-fy
      fn(2,node2)=fn(2,node2)+fy
!
!     rotation z (nonlinear elastic-perfectly-plastic)
!
      theta1=v(6,node1)
      theta2=v(6,node2)
      dtheta=theta2-theta1
      mtrial=ktheta*dtheta
!
      if(dabs(mtrial).le.mp) then
        mom=mtrial
      elseif(mtrial.gt.0.d0) then
        mom=mp
      else
        mom=-mp
      endif
!
      fn(6,node1)=fn(6,node1)-mom
      fn(6,node2)=fn(6,node2)+mom
!
      return
      end
