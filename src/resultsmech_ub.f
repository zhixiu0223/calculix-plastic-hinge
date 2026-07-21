!
!     CalculiX - A 3-dimensional finite element program
!     UB (2D elastic beam) prototype, v2 (with rotation transform)
!
!     post-processing for user element type UB: computes the element
!     nodal force vector in the beam's LOCAL frame (f_local=K_local*
!     u_local, u_local obtained by rotating the current global nodal
!     displacements via the same direction-cosine transform used in
!     e_c3d_ub.f), then rotates the result back to the GLOBAL frame
!     (fn is always stored in global directions) before accumulating
!     into fn. E,A,I are independently recomputed from prop here, not
!     shared state -- same pattern resultsmech_uh.f uses for HINGE2's
!     M=ktheta*dtheta (see CalculiX_HINGE2_交接文件_v1.md 2.5節).
!
!     f_local(1,4) = axial force  (beam's own local x)
!     f_local(2,5) = shear force  (beam's own local y)
!     f_local(3,6) = bending moment (about z, invariant under the 2D
!                    rotation transform)
!
      subroutine resultsmech_ub(nelem,mi,ipkon,kon,co,v,fn,ielprop,
     &  prop)
!
      implicit none
!
      integer nelem,mi(*),ipkon(*),kon(*),ielprop(*),index,indexe,
     &  konl(2),p,q,r
!
      real*8 v(0:mi(2),*),fn(0:mi(2),*),prop(*),co(3,*),e,a,binert,
     &  dx,dy,dl,eal,c1,c2,c3,k(6,6),c,sn,t(6,6),ug(6),ul(6),fl(6),
     &  fg(6)
!
      indexe=ipkon(nelem)
      konl(1)=kon(indexe+1)
      konl(2)=kon(indexe+2)
!
      dx=co(1,konl(2))-co(1,konl(1))
      dy=co(2,konl(2))-co(2,konl(1))
      dl=dsqrt(dx*dx+dy*dy)
!
      c=dx/dl
      sn=dy/dl
!
      index=ielprop(nelem)
      e=prop(index+1)
      a=prop(index+2)
      binert=prop(index+3)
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
!     current GLOBAL displacements, physical dof order (u,v,theta_z)
!     per node -- global dof slots 1,2,6
!
      ug(1)=v(1,konl(1))
      ug(2)=v(2,konl(1))
      ug(3)=v(6,konl(1))
      ug(4)=v(1,konl(2))
      ug(5)=v(2,konl(2))
      ug(6)=v(6,konl(2))
!
!     ul = T * ug  (rotate into the beam's local frame)
!
      do p=1,6
        ul(p)=0.d0
        do q=1,6
          ul(p)=ul(p)+t(p,q)*ug(q)
        enddo
      enddo
!
!     fl = K_local * ul
!
      do p=1,6
        fl(p)=0.d0
        do q=1,6
          fl(p)=fl(p)+k(p,q)*ul(q)
        enddo
      enddo
!
!     fg = T^T * fl  (rotate the force vector back to global, since
!     fn is always stored in global directions)
!
      do p=1,6
        fg(p)=0.d0
        do r=1,6
          fg(p)=fg(p)+t(r,p)*fl(r)
        enddo
      enddo
!
      fn(1,konl(1))=fn(1,konl(1))+fg(1)
      fn(2,konl(1))=fn(2,konl(1))+fg(2)
      fn(6,konl(1))=fn(6,konl(1))+fg(3)
      fn(1,konl(2))=fn(1,konl(2))+fg(4)
      fn(2,konl(2))=fn(2,konl(2))+fg(5)
      fn(6,konl(2))=fn(6,konl(2))+fg(6)
!
      return
      end
