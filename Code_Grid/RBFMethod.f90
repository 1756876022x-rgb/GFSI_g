
!radial basis functions method
!采用径向基函数的插值方法
!参考文献: 王刚  一种基于径向基函数的非结构混合网格变形技术. 西北工业大学学报 V29(5) 2011
!参考文献: T.C.S. Rendall  Efficient mesh motion using radial basis functions with data reduction algorithms. Journal of Computational Physics 228 (2009) 6231–6249
subroutine RBFMethod(iflag)
    use MODULE_GRID
    implicit none
    integer iflag
    real*8, external :: Volm3
    real*8, allocatable :: omega(:,:),resid(:,:),phiMatrixAdd(:,:),omegaAdd(:,:)  !, ZB_JD0(:,:)      !ZB_JD0节点的初始坐标
    integer, allocatable :: iSelect(:),iSelectAdd(:)   !iSelect所有选取的样本集合
    integer iSelectMax,iSelectSum,iSelectAddMax   !iSelectAdd每次采用贪心算法选取的样本数目,iSelect所有选取的样本集合
    integer i,j,k,m,ib,i0,i2,i20,ib0,iAdd,WGTS_SMT1,WGTS_SMT2
    real*8 Rdef,err,errMax,eta,phi,vctr(2:4),vctrSum(2:4),WGTJZX_DWG
    real*8 alf,a1,a2,rr,alf2



    !人为移动边界
!    do ib = 1,JDZS_BJ(BJZS_WM)
!        ib0 = JD_BJDYJD(ib)
!        ZB_JD(4,ib0) = ZB_JD(4,ib0)-(dsin(ZB_JD(3,ib0)*3))*ZB_JD(3,ib0)*ZB_JD(3,ib0)*0.5
!    enddo
!    alf=20*3.14159/180
!    do ib = 1,JDZS_BJ(BJZS_WM)
!        i = JD_BJDYJD(ib)
!        rr = ZB_JD(2,i)**2+ZB_JD(4,i)**2; rr = dsqrt(rr); if(rr < 1.E-20) cycle
!        alf2 = ZB_JD(4,i)/rr; alf2 = dmin1(dble(1),dmax1(dble(-1),alf2)); alf2 = dasin(alf2)
!        if(ZB_JD(2,i) < 0.) alf2 = 3.15159-alf2; alf2 = alf2-alf
!	    ZB_JD(2,i) = rr*dcos(alf2)
!	    ZB_JD(4,i) = rr*dsin(alf2)
!    enddo




    iSelectAddMax = 5     !每次增加的样本数目
    iSelectMax = 50000            !总共最大样本数目,iSelectMax<iSelectAddMax则变成Rendall算法
    Rdef = 5                     !径向基函数作用的半径
    err = 1.E-9                      !插值误差控制
    iflag = 0


    if(SCWGFF == 2) then      !需要注意???????????????????????????????????????????????????????????????????????????????????????????????????????????????????
        WGTS_SMT1 = 0; WGTS_SMT2 = 1
        write(*,*) '  Mesh Deformation is Based on RBF Interpolation Method.'
    endif

    !分配内存
    allocate (omega(2:4,iSelectMax),omegaAdd(2:4,iSelectAddMax),phiMatrixAdd(iSelectAddMax,iSelectAddMax),resid(2:4,JDZS_BJ(BJZS_WM)))
    omega(:,:) = 0; omegaAdd(:,:) = 0; phiMatrixAdd(:,:) = 0; resid(:,:) = 0
    allocate (iSelect(iSelectMax),iSelectAdd(iSelectAddMax)); iSelect(:) = 0; iSelectAdd(:) = 0


    !采用王刚的算法进行样本精简
    !赋初值
    iSelectSum = 0
    omega(:,:) = 0
    iSelect(:) = 0
    iSelectMax = min(iSelectMax,JDZS_BJ(BJZS_WM)-20)
    resid(:,:) = 0
    do ib = 1,JDZS_BJ(BJZS_WM)
        ib0 = JD_BJDYJD(ib)
        resid(:,ib) = ZB_JD(:,ib0)-ZB_JD0(:,ib0)   !初始时残差即位移
    enddo


    !开始循环
    do k = 1,100
        !采用Rendall的算法选取iSelectAddMax个样本
        !选取三个初始新增样本
        iSelectAdd(:) = 0
        do i = 1,3
            do ib = 1,JDZS_BJ(BJZS_WM)
                if(ib < (i-1)*JDZS_BJ(BJZS_WM)/3) cycle      !三个样本尽量分开

                !不能是已选样本
                do i2 = 1,iSelectSum
                    if(ib == iSelect(i2)) exit
                enddo
                if(i2 <= iSelectSum)cycle

                iSelectAdd(i) = ib
                exit
            enddo
        enddo

        !开始Rendall算法
        do iAdd = 3,iSelectAddMax-1
            if(iSelectSum+iAdd > iSelectMax) exit

            !形成phi矩阵
            phiMatrixAdd(:,:) = 0
            do i = 1,iAdd
                ib0 = JD_BJDYJD(iSelectAdd(i))
                do i2 = i,iAdd
                    i20 = JD_BJDYJD(iSelectAdd(i2))
                    vctr(:) = ZB_JD0(:,i20)-ZB_JD0(:,ib0)              !两点间矢径
                    eta = (.slqm. vctr(:))/Rdef; if(eta > 1) eta = 1
                    phiMatrixAdd(i2,i) = ((1-eta)**4)*(1+4*eta)   !径向基函数,Wendland’s C2函数
                    phiMatrixAdd(i,i2) =phiMatrixAdd(i2,i)                     ! ((1-eta)**4)*(1+4*eta)
                enddo
            enddo
            
            call AInvers2(phiMatrixAdd(1:iAdd,1:iAdd),iAdd,i)      !求phi的逆矩阵


            !计算权值系数矢量
            do i = 1,iAdd
                omegaAdd(:,i) = 0
                do i2 = 1,iAdd
                    ib = iSelectAdd(i2)
                    omegaAdd(:,i) = omegaAdd(:,i)+phiMatrixAdd(i2,i)*resid(:,ib)
                enddo
            enddo


            !找出误差最大的节点,加入新增样本集合
            errMax = 0
            do ib = 1,JDZS_BJ(BJZS_WM)
                ib0 = JD_BJDYJD(ib)

                vctrSum(:) = 0
                do i = 1,iAdd
                    i0 = JD_BJDYJD(iSelectAdd(i))
                    vctr(:) = ZB_JD0(:,i0)-ZB_JD0(:,ib0)     !两点间矢径
                    eta = (.slqm. vctr(:))/Rdef; if(eta > 1) eta = 1
                    phi = ((1-eta)**4)*(1+4*eta)                !径向基函数
                    vctrSum(:) = vctrSum(:)+phi*omegaAdd(:,i)
                enddo
                vctr(:) = resid(:,ib)-vctrSum(:)                  !误差
                if(errMax > (.slqm. vctr(:))) cycle

                errMax = .slqm. vctr(:)
                iSelectAdd(iAdd+1) = ib          !加入新增样本
            enddo
        enddo


        !将新增样本加入样本集
        do iAdd = 1,iSelectAddMax
            i = iSelectAdd(iAdd); if(i == 0) exit

!            do i2 = 1,iSelectSum
!                if(i == iSelect(i2)) exit
!            enddo

!            if(i2 <= iSelectSum) then !是已选样本
!                omega(:,i2) = omega(:,i2)+omegaAdd(:,iAdd)                                   !更新权值系数矢量

!            else                                     !不是已选样本
                if(iSelectSum+1 > iSelectMax) exit
                iSelectSum = iSelectSum+1
                iSelect(iSelectSum) = i
                omega(:,iSelectSum) = omegaAdd(:,iAdd) !更新权值系数矢量
!            endif
        enddo

        if((iAdd <= iSelectAddMax) .or. (iSelectSum == iSelectMax)) exit


        !计算残差
        do ib = 1,JDZS_BJ(BJZS_WM)
            ib0 = JD_BJDYJD(ib)
            vctrSum(:) = 0
            do iAdd = 1,iSelectAddMax
                i0 = JD_BJDYJD(iSelectAdd(iAdd))
                vctr(:) = ZB_JD0(:,i0)-ZB_JD0(:,ib0)     !两点间矢径
                eta = (.slqm. vctr(:))/Rdef; if(eta > 1) eta = 1
                phi = ((1-eta)**4)*(1+4*eta)                 !径向基函数
                vctrSum(:) = vctrSum(:)+phi*omegaAdd(:,iAdd)
            enddo
            resid(:,ib) = resid(:,ib)-vctrSum(:)            !更新残值
        enddo

        !判断残差是否满足精度要求
        errMax = 0
        do ib = 1,JDZS_BJ(BJZS_WM)
            errMax = dmax1(errMax, .slqm. resid(:,ib))
        enddo
        if((iSelectSum > iSelectMax/2) .and. (errMax < err)) exit
    enddo



    !将边界位移插值到内场
    !$OMP PARALLEL DO PRIVATE(i20,eta,phi,vctr,vctrSum) NUM_THREADS(JCZS)
    do  i = JDZS(WGTS_SMT1)+1,JDZS(WGTS_SMT2)
        vctrSum(:) = 0
        do i2 = 1,iSelectSum
            i20 = JD_BJDYJD(iSelect(i2))
            vctr(:) = ZB_JD0(:,i20)-ZB_JD0(:,i)   !节点i到样本的矢径
            eta = (.slqm. vctr(:))/Rdef; if(eta > 1) eta = 1
            phi = ((1-eta)**4)*(1+4*eta)            !径向基函数
            vctrSum(:) = vctrSum(:)+phi*omega(:,i2)
        enddo
        ZB_JD(:,i) = ZB_JD0(:,i)+vctrSum(:)
    enddo
    !$OMP END PARALLEL DO



    !输出基函数的点
    open(1,file = './Output/RBFPoint.plt')
    write(1,*)'variables = x,y,z,omega_x,omega_y,omega_z'
    do i = 1,iSelectSum
        i0 = JD_BJDYJD(iSelect(i))
	    write(1,"(6(E13.6,2X))") ZB_JD0(:,i0),omega(:,i)
    enddo
    close(1)



    !检查网格体积
    if(SCWGFF == 2) call NegativeVolumeWrite(iflag)
    WGTJZX_DWG=1.e-20
    if(SCWGFF > 0) then
        do m = WGZS(WGTS_SMT1)+1,WGZS(WGTS_SMT2)
            if(Volm3(m) > WGTJZX_DWG) cycle
            iflag = 1
            write(*,"(6X,'Negative volume happened. Dynamic grid for volume grid is unsuccessful.')")
            return
        enddo
    endif


    return

    !输出网格
    !需要改进?????????????????????????????????????????????
    open(5,file = './Output/Grid.plt') 
    do k = 1,WGTSZS
        write(5,*) 'variables=x,y,z'
!        write(5,*) 'zone,n=',JDZS(k)-JDZS(k-1),',e= ',WGZS(k)-WGZS(k-1),',f=fepoint,et=quadrilateral'
        write(5,*) 'zone,n=',JDZS(k)-JDZS(k-1),',e= ',WGZS(k)-WGZS(k-1),',f=fepoint,et=brick'
        do i = JDZS(k-1)+1,JDZS(k)
            write(5,*) ZB_JD(:,i)
        enddo
        do m = WGZS(k-1)+1,WGZS(k)
            do j = 1,WGSYJDXH(m)-WGSYJDXH(m-1)
                GRDNOD(j) = WGSYJD(WGSYJDXH(m-1)+j)-JDZS(k-1)
            enddo
            if(j == 9) write(5,*) GRDNOD(1:8)
            if(j == 7) write(5,*) GRDNOD(1),GRDNOD(1:3),GRDNOD(4),GRDNOD(4:6)
            if(j == 6) write(5,*) GRDNOD(1:4),GRDNOD(5),GRDNOD(5),GRDNOD(5),GRDNOD(5)
            if(j == 5) write(5,*) GRDNOD(1),GRDNOD(1:3),GRDNOD(4),GRDNOD(4),GRDNOD(4),GRDNOD(4)
!            if(j == 5) write(5,*) GRDNOD(1:4)
            if(j == 4) write(5,*) GRDNOD(1),GRDNOD(1:3)
        enddo
    enddo
    close(5)



    deallocate (omega,omegaAdd,phiMatrixAdd,resid,iSelect,iSelectAdd)
end subroutine RBFMethod





!求矩阵A的逆,仍以矩阵A返回
!返回值'iflag = 1'表示方程求解失败
subroutine AInvers2(A,N,iflag)
    implicit none
    integer, intent (in) :: N
    real*8 A(N,N),B(N,N),C(N,2*N)
    integer N1,iflag,i,j,i2,iMax
    real*8 ss,eps


    N1 = 2*N
    iflag = 0
    eps = 1.e-13

    do j = 1,N
        do i = 1,N
            C(i,j) = A(i,j)
        enddo
    enddo
    do j = 1,N
        do i = 1,N
            C(i,j+N) = (i/j)*(j/i)
        enddo
    enddo

    do i2 = 1,N
        iMax = i2

        if(i2 < N) then
            do i = i2+1,N
                if(dabs(C(iMax,i2)) < dabs(C(i,i2))) iMax = i
            enddo
        endif

        if (dabs(C(iMax,i2)) < eps) then
            iflag = 1
            write(*,*) 'MInvers is unsuccessful !!!!!!!!'
            pause; return
        endif

        if (iMax /= i2) then
            do j = i2,N1
                ss = C(i2,j); C(i2,j) = C(iMax,j); C(iMax,j) = ss
            enddo
        endif

        ss = C(i2,i2)
        C(i2,i2) = 1.
        do j = i2+1,N1
            C(i2,j) = C(i2,j)/ss
        enddo
        do i = 1,N
            if (i == i2) cycle

            ss = C(i,i2)
            C(i,i2) = 0.
            do j = i2+1,N1
                C(i,j) = C(i,j)-ss*C(i2,j)
            enddo
        enddo
    enddo

    do i = 1,N
        do j = N+1,N1
            A(i,j-N) = C(i,j)
        enddo
    enddo
end subroutine AInvers2
