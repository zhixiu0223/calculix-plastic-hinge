!
!     CalculiX - A 3-dimensional finite element program
!     HINGE2 (UH) minimal prototype -- results/post-processing
!
!     computes the internal moment for user element type UH (2-node
!     rotational hinge, dof 6 only) from the current nodal rotations,
!     and accumulates it into the global fn (nodal force) array so
!     that reaction moment output (RF) reflects the hinge behaviour.
!
!     M = ktheta * (theta_2 - theta_1)
!     fn(6,node1) += -M   (opposes relative rotation)
!     fn(6,node2) += +M
!
!     ktheta is read from the same prop() array as e_c3d_uh.f (single
!     source of truth -- see *BEAM SECTION ... SECTION=GENERAL card).
!
      subroutine resultsmech_uh(nelem,mi,ipkon,kon,v,fn,ielprop,prop)
!
      implicit none
!
      integer nelem,mi(*),ipkon(*),kon(*),indexe,index,node1,node2,
     &  ielprop(*)
!
      real*8 v(0:mi(2),*),fn(0:mi(2),*),prop(*),ktheta,theta1,theta2,
     &  mom
!
      index=ielprop(nelem)
      ktheta=prop(index+1)
!
      indexe=ipkon(nelem)
      node1=kon(indexe+1)
      node2=kon(indexe+2)
!
      theta1=v(6,node1)
      theta2=v(6,node2)
      mom=ktheta*(theta2-theta1)
!
      fn(6,node1)=fn(6,node1)-mom
      fn(6,node2)=fn(6,node2)+mom
!
      return
      end
