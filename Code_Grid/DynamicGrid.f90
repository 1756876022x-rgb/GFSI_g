

    !采用直接插值方法: IDW.
    subroutine DynamicGrid()
    use MODULE_GRID
    implicit none
    real*8, external :: Volm3     !定义变量
    integer iflag
    integer i,j,k,m,ib,ib0,NUM,NUM2
    real*8 afctr,bfctr,ds,Ldef,weit,weitSum,vctr(2:4),vctrSum(2:4)
    real*8 alf,a1,a2,rr,alf2,Clock1,Clock2,dt

    iflag = 0; afctr = 5; bfctr = 5     !赋值

    write(*,*) '  Mesh Deformation is Based on Direct Interpolation Method.'

    !计算区域的特征尺度Ldef
    Ldef = 0.; vctr(:) = 0.
    do i = 1,JDZS(WGTSZS)     !计算最大值
        vctr(2) = dmax1(vctr(2),ZB_JD(2,i))
        vctr(3) = dmax1(vctr(3),ZB_JD(3,i))
        vctr(4) = dmax1(vctr(4),ZB_JD(4,i))
    enddo
    do i = 1,JDZS(WGTSZS)     !计算尺度
        Ldef = dmax1(Ldef,vctr(2)-ZB_JD(2,i))
        Ldef = dmax1(Ldef,vctr(3)-ZB_JD(3,i))
        Ldef = dmax1(Ldef,vctr(4)-ZB_JD(4,i))
    enddo

    JDSX(:) = 0
    !$OMP PARALLEL NUM_THREADS(JCZS)
    !标记边界属性
    !$OMP DO
    do ib = 1,JDZS_BJ(BJZS_DCM1)    !标记所有的物面和远场边界节点
        JDSX(JD_BJDYJD(ib)) = -1
    enddo
    !$OMP END DO

    !$OMP SINGLE
    call CPU_Time(Clock1)
    NUM = 1000     !定义一个常数
    NUM2 = JDZS(WGTSZS); dt = 60.
#ifdef _OPENMP
    NUM2 = NUM2/JCZS; dt = 60.*JCZS
#endif
    !$OMP END SINGLE

    !将边界位移插值到内场
    !$OMP DO PRIVATE(ib0,ds,weit,weitSum,vctr,vctrSum)
    do  i = 1,JDZS(WGTSZS)
        if(i <= NUM2) then
            if(mod(i,NUM) == 0) then
                call CPU_Time(Clock2)
                write(*,100) i*100/NUM2,(NUM2-i)*(Clock2-Clock1)/dt/i     !计算时间
            endif
        endif

        if(JDSX(i) /= 0) cycle     !对所有的内部节点进行循环


        !计算加权位移
        weitSum = 0; vctrSum(:) = 0
        do ib = 1,JDZS_BJ(BJZS_DCM1)    !所有的物面和远场边界节点是运动的输入
            ib0 = JD_BJDYJD(ib)
            vctr(:) = ZB_JD(:,ib0)-ZB_JD0(:,ib0)         !边界位移
            ds = .slqm. (ZB_JD0(:,i)-ZB_JD0(:,ib0))    !当前节点到边界的距离(在原始网格上)

            weit = (Ldef/ds)**afctr     !计算权值
            weitSum = weitSum+weit
            vctrSum(:) = vctrSum(:)+weit*vctr(:)
        enddo
        vctr(:) = vctrSum(:)/weitSum     !得到位移

        ZB_JD(:,i) = ZB_JD0(:,i)+vctr(:)     !得到新值
    enddo
    !$OMP END DO
    !$OMP END PARALLEL


    !检查网格体积
    call NegativeVolumeWrite(iflag)

100 format(6X,'Finished:',I3,'%;   Remained(Mins):',F8.2)
    end subroutine DynamicGrid


    !输出体积为负的网格
    subroutine NegativeVolumeWrite(iflag)
    use MODULE_GRID
    implicit none
    integer iflag     !定义变量
    real*8, external :: Volm3
    real*8 er,volMin,aa
    integer i,j,k,m,jd,iGSum,NINSum


    iflag = 0     !赋值

    er = 1.e-20
    volMin = 1.e+7
    do k = 1,WGTSZS
        iGSum = 0     !计算近似负体积的网格数目
        do m = 1,WGZS(WGTSZS)
            aa = Volm3(m)
            volMin = dmin1(volMin,aa)
            if(aa <= er) iGSum = iGSum+1     !数目+1
        enddo
        if(iGSum == 0) cycle

        iflag = 1


        write(*,*) 'Negative volume is found, minimum volume is:',volMin,'number is:',iGSum     !输出结果
        write(*,*) 'Please check the grid in file GridErr.plt'
        open(5,file = './Output/GridErr.plt')      !输出Tecplot
        write(5,*) 'variables=x,y,z'

        if(iGSum*20 > WGZS(k)-WGZS(k-1)) then
            write(5,*) 'zone,n=',JDZS(k)-JDZS(k-1),',e= ',iGSum,',f=fepoint,et=brick'
            do i = JDZS(k-1)+1,JDZS(k)      !输出坐标
                write(5,*) ZB_JD(:,i)
            enddo
            do m = WGZS(k-1)+1,WGZS(k)      !输出拓扑
                if(Volm3(m) > er) cycle

                do j = 1,WGSYJDXH(m)-WGSYJDXH(m-1)
                    GRDNOD(j) = WGSYJD(WGSYJDXH(m-1)+j)-JDZS(k-1)
                enddo
                if(j == 9) write(5,*) GRDNOD(1:8)      !不同拓扑
                if(j == 7) write(5,*) GRDNOD(1),GRDNOD(1:3),GRDNOD(4),GRDNOD(4:6)
                if(j == 6) write(5,*) GRDNOD(1:4),GRDNOD(5),GRDNOD(5),GRDNOD(5),GRDNOD(5)
                if(j == 5) write(5,*) GRDNOD(1),GRDNOD(1:3),GRDNOD(4),GRDNOD(4),GRDNOD(4),GRDNOD(4) !四面体
            enddo
        else
            NINSum = 0      !计算负体积网格的节点数目
            do m = WGZS(k-1)+1,WGZS(k)
                if(Volm3(m) > er) cycle      !体积为正

                do j = 1,WGSYJDXH(m)-WGSYJDXH(m-1)
                    jd = WGSYJD(WGSYJDXH(m-1)+j)-JDZS(k-1)
                    do i = 1,NINSum
                        if(NIN(i) == jd) exit      !如果已经记录
                    enddo
                    if(i <= NINSum) cycle
                    NINSum = NINSum+1; NIN(NINSum) = jd; JDSX(jd) = NINSum      !用一个数组记录这些节点
                enddo
            enddo

            write(*,*) (NIN(i), i = 1,NINSum)

            write(5,*) 'zone,n=',NINSum,',e= ',iGSum,',f=fepoint,et=brick'
            do i = 1,NINSum      !输出坐标
                write(5,*) ZB_JD(:,NIN(i))
            enddo
            do m = WGZS(k-1)+1,WGZS(k)      !输出拓扑
                if(Volm3(m) > er) cycle

                do j = 1,WGSYJDXH(m)-WGSYJDXH(m-1)
                    GRDNOD(j) = JDSX(WGSYJD(WGSYJDXH(m-1)+j)-JDZS(k-1))
                enddo
                if(j == 9) write(5,*) GRDNOD(1:8)     !不同拓扑
                if(j == 7) write(5,*) GRDNOD(1),GRDNOD(1:3),GRDNOD(4),GRDNOD(4:6)
                if(j == 6) write(5,*) GRDNOD(1:4),GRDNOD(5),GRDNOD(5),GRDNOD(5),GRDNOD(5)
                if(j == 5) write(5,*) GRDNOD(1),GRDNOD(1:3),GRDNOD(4),GRDNOD(4),GRDNOD(4),GRDNOD(4)     !四面体
            enddo
        endif
        close(5)
    enddo
    end subroutine NegativeVolumeWrite