

    !将CSD的模态插值到CFD网格
    !选择合适的投影平面,如xy平面
    subroutine Mode_CSD2CFD()
    use MODULE_GFSI
    implicit none
    integer i,j,k,k6,m,i1,i2,ib    !定义变量
    real*8 Pai,alf,rr,xzjd_x
    real*8, allocatable :: GYZL2(:,:)
    character*40 nameTemp

    !读取网格
    call ReadGridInfo3()
    
    write(*,*) 'Mode interpolation starts ...'

    do k6 = 1,BJZS_FSI
        !读取振型
        !nameTemp = trim(MODENAME(k6))//'.mod' 
        nameTemp = './Input/FSI/mode.mod'
        open(1,file = trim(nameTemp))
        read(1,*) ZXZS,JDZS_CSD    !振型数目
        ZXZS2 = 2*ZXZS; ZXZS3 = ZXZS*3
        allocate(GYZL(ZXZS,ZXZS),GYGD(ZXZS,ZXZS),PLSL(ZXZS))    !分配空间
        GYZL(:,:) = 0.; GYGD(:,:) = 0.; PLSL(:) = 0.
        do i = 1,ZXZS
            read(1,*) (GYZL(j,i), j = 1,ZXZS)
        enddo

        allocate(ZBJD_CSD(2:4,JDZS_CSD),JGZX_CSD(JDZS_CSD,ZXZS3))
        read(1,*) (PLSL(i), i = 1,ZXZS)
        JGZX_CSD(:,:) = 0
        do i = 1,JDZS_CSD
            read(1,*) ZBJD_CSD(:,i),JGZX_CSD(i,:)
        enddo
        close(1)

        !将结构振型插值到气动网格上
        allocate(JGZX_CFD(ZXZS3,JDZS_BJ(BJFB_FSI(BJZS_FSI)))); JGZX_CFD(:,:) = 0.
        call Spline_CSD2CFD(k6)

        GYGD(:,:) = 0. !广义刚度
        do i = 1,ZXZS
            GYGD(i,i) = GYZL(i,i)*PLSL(i)*PLSL(i)
        enddo

        !将质量阵和刚度阵变换成A和B
        allocate(GYZL2(ZXZS,ZXZS)); GYZL2(:,:) = GYZL(:,:)    !分配空间
        call AInvers2(GYZL2,ZXZS,i)   !求质量阵的逆矩阵 !动气弹
        allocate(AMATRIX(ZXZS2,ZXZS2),BMATRIX(ZXZS,ZXZS2))    !分配空间
        AMATRIX(:,:) = 0.; BMATRIX(:,:) = 0.
        do i = 1,ZXZS
            AMATRIX(ZXZS+i,i) = 1.
        enddo
        do i = 1,ZXZS    !计算矩阵A
            do i2 = 1,ZXZS
                do j = 1,ZXZS
                    AMATRIX(i2,ZXZS+i) = AMATRIX(i2,ZXZS+i)-GYZL2(j,i)*GYGD(i2,j)    !广义质量的逆乘以刚度
                enddo
            enddo
        enddo
        do i = 1,ZXZS    !计算矩阵B
            BMATRIX(:,ZXZS+i) = GYZL2(:,i)
        enddo


        !记录CFD网格的振型
        open(1,file = trim(MODENAME(k6)))
        write(1,*) ZXZS
        do i = 1,ZXZS
            write(1,*) (GYZL(j,i), j = 1,ZXZS)    !广义质量
        enddo
        do i = 1,ZXZS2
            write(1,*) (AMATRIX(j,i), j = 1,ZXZS2)    !矩阵A
            write(1,*) (BMATRIX(j,i), j = 1,ZXZS)    !矩阵B
        enddo
        do i = 1,ZXZS
            write(1,*) PLSL(i)    !频率矢量
            do j = JDZS_BJ(BJFB_FSI(k6)-1)+1,JDZS_BJ(BJFB_FSI(k6))
                write(1,*) JGZX_CFD(3*i-2 : 3*i, j)
            enddo
        enddo
        close(1)


        !输出Tecplot
        open(3,file = './Output/Mode_CFD.plt')
        do k = 1,BJZS_FSI
            select case(ZXZS3/3)
            case(1)
                write(3,*)'variables = x,y,z,x1,y1,z1'
            case(2)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2'
            case(3)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2,x3,y3,z3'
            case(4)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4'
            case(5)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4,x5,y5,z5'
            case(6)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4,x5,y5,z5,x6,y6,z6'
            case(7)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4,x5,y5,z5,x6,y6,z6,x7,y7,z7'
            case(8)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4,x5,y5,z5,x6,y6,z6,x7,y7,z7,x8,y8,z8'
            case(9)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4,x5,y5,z5,x6,y6,z6,x7,y7,z7,x8,y8,z8,x9,y9,z9'
            case(10)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4,x5,y5,z5,x6,y6,z6,x7,y7,z7,x8,y8,z8,x9,y9,z9,x10,y10,z10'
            case(11)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4,x5,y5,z5,x6,y6,z6,x7,y7,z7,x8,y8,z8,x9,y9,z9,x10,y10,z10,x11,y11,z11'
            case(12)
                write(3,*)'variables = x,y,z,x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4,x5,y5,z5,x6,y6,z6,x7,y7,z7,x8,y8,z8,x9,y9,z9,x10,y10,z10,x11,y11,z11,x12,y12,z12'
            case default
                pause '振型数目超过12个,请修改输出文件中的头文件,variables = '
            end select

            write(3,*) 'zone,n = ',JDZS_BJ(k)-JDZS_BJ(k-1),',e = ',WGZS_BJ(k)-WGZS_BJ(k-1),',f=fepoint,et=quadrilateral'
            do i = JDZS_BJ(k-1)+1,JDZS_BJ(k)
                write(3,"(50(E13.6,2X))") ZB_JD0(:,JD_BJDYJD(i)),(JGZX_CFD(j,i),j = 1,ZXZS3)    !输出振型
            enddo
            do m = WGZS_BJ(k-1)+1,WGZS_BJ(k)    !输出网格拓扑
                i1 = WGSYJDXH_BJ(m-1); i2 = WGSYJDXH_BJ(m)
                if(i1+3 < i2) write(3,*) (WGSYJD_BJ(i)-JDZS_BJ(k-1), i = i1+1,i1+4)
                if(i1+3 == i2) write(3,*) (WGSYJD_BJ(i)-JDZS_BJ(k-1), i = i1+1,i2),WGSYJD_BJ(i2)-JDZS_BJ(k-1)
            enddo
        enddo
        close(3)

        !释放内存
        deallocate(ZBJD_CSD,JGZX_CSD,JGZX_CFD)
        deallocate(GYZL,GYGD,PLSL,GYZL2,AMATRIX,BMATRIX)
    enddo

    write(*,*) 'Mode interpolation ends.'

    !释放内存
    deallocate (JDZS,WGZS,MZS,ZB_JD0,ZB_JD000)
    deallocate (WGSYMXH,WGSYM,WGSYLJ,SFKY_WG,WGSYJDXH,WGSYJD)
    deallocate (MLJWG,MSYJDXH,MSYJD,JDLJWGXH,JDLJWG)
    deallocate (JDZS_BJ,WGZS_BJ,JD_BJDYJD,WG_BJDYWG,WGSYJDXH_BJ,WGSYJD_BJ)
    end subroutine Mode_CSD2CFD

    
    
    
    
    !求矩阵A的逆,仍以矩阵A返回
    !返回值'iflag = 1'表示方程求解失败
    !subroutine AInvers2(A,N,iflag)
    !    implicit none
    !    integer, intent (in) :: N    !定义变量
    !    real*8 A(N,N),B(N,N),C(N,2*N)
    !    integer N1,iflag,i,j,i2,iMax
    !    real*8 ss,eps
    !
    !
    !    N1 = 2*N    !赋值
    !    iflag = 0
    !    eps = 1.e-13
    !
    !    do j = 1,N    !矩阵转置
    !        do i = 1,N
    !            C(i,j) = A(i,j)
    !        enddo
    !    enddo
    !    do j = 1,N    !矩阵赋值
    !        do i = 1,N
    !            C(i,j+N) = (i/j)*(j/i)
    !        enddo
    !    enddo
    !
    !    do i2 = 1,N
    !        iMax = i2
    !
    !        if(i2 < N) then
    !            do i = i2+1,N
    !                if(dabs(C(iMax,i2)) < dabs(C(i,i2))) iMax = i    !记录元素位置
    !            enddo
    !        endif
    !
    !        if (dabs(C(iMax,i2)) < eps) then
    !            iflag = 1
    !            write(*,*) 'MInvers is unsuccessful !!!!!!!!'    !求逆失败
    !            pause; return
    !        endif
    !
    !        if (iMax /= i2) then
    !            do j = i2,N1
    !                ss = C(i2,j); C(i2,j) = C(iMax,j); C(iMax,j) = ss    !元素交换
    !            enddo
    !        endif
    !
    !        ss = C(i2,i2)
    !        C(i2,i2) = 1.
    !        do j = i2+1,N1
    !            C(i2,j) = C(i2,j)/ss
    !        enddo
    !        do i = 1,N
    !            if (i == i2) cycle
    !
    !            ss = C(i,i2)
    !            C(i,i2) = 0.
    !            do j = i2+1,N1
    !                C(i,j) = C(i,j)-ss*C(i2,j)
    !            enddo
    !        enddo
    !    enddo
    !
    !    do i = 1,N    !变序后赋值给A
    !        do j = N+1,N1
    !            A(i,j-N) = C(i,j)
    !        enddo
    !    enddo
    !end subroutine AInvers2
