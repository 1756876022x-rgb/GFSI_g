

    !流场初始化
    subroutine FlowInitial
    use MODULE_CFD
    use Module_CBT
    implicit none
    real*8 vctr(2:4),zbi1(2:4),C1,C2,SMax,tMax,v3d,Tu,dsAV
    real*8 TMin,Tm,CMu,Tao1,Tao3,TaoA,F2,VSum
    integer i,j,m,n,nf,mk,k
    character*3  NamTemp
    character*100 k_string,Force_BJ_T,tail,head !ZCX

    open(201,file = './Output/CompInfo.dat',position = 'append')

    if(SSJBS <= 1) then
        if(NXJSLX0 == 0) then			!Euler
            write(*,*) '* Solve Euler equations. *'
            write(201,*) '* Solve Euler equations. *'
        endif

        if((NXJSLX0 > 0) .and. (NXJSLX0 < 10)) then			!Laminar NS
            write(*,*) '* Solve laminar Navier-Stokes equations. *'
            write(201,*) '* Solve laminar Navier-Stokes equations. *'
        endif 

        if((NXJSLX0 >= 20) .and. (NXJSLX0 < 30)) then      !SA model
            write(*,*) '* Solve turbulent NS equations coupled with SA model. *'
            write(201,*) '* Solve turbulent NS equations coupled with SA model. *'
        endif

        if((NXJSLX0 >= 30) .and. (NXJSLX0 < 40)) then      !KW model
            write(*,*) '* Solve turbulent NS equations coupled with KW model. *'
            write(201,*) '* Solve turbulent NS equations coupled with KW model. *'
        endif
    endif

    !不续算
    if(SFXS == 0) then

        if(SSJBS <= 1) then     !输出计算设置信息

            !NS
            if(NXJSLX0 == 0) write(*,*) '* Euler equations uses uniform flow variables. *'
            if(NXJSLX0 == 0) write(201,*) '* Euler equations uses uniform flow variables. *'
            if(NXJSLX0 > 0) write(*,*) '* NS equations uses uniform flow variables. *'
            if(NXJSLX0 > 0) write(201,*) '* NS equations uses uniform flow variables. *'

            dsAV = 0.   !计算物面距离的平均值
            do m = 1,WGZS_BJ(BJZS_WM)
                dsAV = dsAV+DWMZXJL(WG_BJDYWG(m))
            enddo
            dsAV = dsAV/WGZS_BJ(BJZS_WM)
            do m = 1,WGZS(WGTSZS)      !注意,默认为XOZ平面
                SMax = DWMZXJL(m)/dsAV; SMax = max(1.,SMax); SMax = (log(SMax))/6; SMax = min(1.,max(0.,SMax))
                SMax = SMax*LLMHS; if(NXJSLX == 0) SMax = LLMHS

                YSBL(1,m) = 1.
                YSBL(2,m) = SMax*dcos(LLYJ) !U
                YSBL(3,m) = 0
                YSBL(4,m) = SMax*dsin(LLYJ) !W
                YSBL(5,m) = 1./GAMMA_NS
            enddo

            !SA
            if((NXJSLX0 >= 20) .and. (NXJSLX0 < 30)) then

                if(SSJBS <= 1) write(*,*) '* SA Model uses uniform work variable. *'
                if(SSJBS <= 1) write(201,*) '* SA Model uses uniform work variable. *'
                VC(:) = VCFLOW

                !SST
            elseif((NXJSLX0 >= 30) .and. (NXJSLX0 < 40)) then

                if(SSJBS <= 1) write(*,*) '* KW Model uses uniform work variables. *'
                if(SSJBS <= 1) write(201,*) '* KW Model uses uniform work variables. *'

                do m = 1,WGZS(WGTSZS)       !计算SST模型的流场初始化
                    C1 = 45.8; C2 = 1.68
                    SMax = C2/C1/2.
                    tMax = (-C1*SMax+C2)*SMax

                    KWT(1,m) = dmax1(KWFLOW(1),(-C1*DWMZXJL(m)+C2)*DWMZXJL(m))  !k

                    v3d = dmax1(100.*KWT(1,m)/tMax,0.009)
                    KWT(2,m) = dmax1(-12444.*DWMZXJL(m)+0.54,1.*KWT(1,m)/v3d)   !omega
                enddo

                if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) then !转捩模型的流场初始化
                    do m = 1,WGZS(WGTSZS)
                        Tu = 100.*(dsqrt(2.*KWT(1,m)/3.))/LLMHS; Tu = dmax1(0.027, Tu)

                        GAMMAT(m) = 1.
                        if(Tu <= 1.3) then  !分段
                            RETHETA2(m) = 1173.51-589.428*Tu+0.2196/Tu/Tu
                        else
                            RETHETA2(m) = 331.5*((Tu-0.5658)**(-0.671))
                        endif
                    enddo
                endif

            endif

        else
            !use existed flow variables
        endif

        !续算
    else   !读取上一次的流场值

        if(SSJBS == SSJBS0+1) then

            if(NXJSLX0 == 0) write(*,*) '* Euler equations uses existed flow variables. *'
            if(NXJSLX0 == 0) write(201,*) '* Euler equations uses existed flow variables. *'
            if(NXJSLX0 > 0) write(*,*) '* NS equations uses existed flow variables. *'
            if(NXJSLX0 > 0) write(201,*) '* NS equations uses existed flow variables. *'

            if((NXJSLX0 >= 20) .and. (NXJSLX0 < 30)) then
                if(SSJBS <= 1) write(*,*) '* SA Model uses existed work variable. *'
                if(SSJBS <= 1) write(201,*) '* SA Model uses existed work variable. *'
            elseif((NXJSLX0 >= 30) .and. (NXJSLX0 < 40)) then
                if(SSJBS <= 1) write(*,*) '* KW Model uses existed work variables. *'
                if(SSJBS <= 1) write(201,*) '* KW Model uses existed work variables. *'
            endif

            if(SFHXFY==0) then
                open(1,file = './Input/XuSuan/NSData',form = 'unformatted')  !打开流场文件
                read(1) ZDCZ_E
                read(1) (YSBL(:,m),m = 1,WGZS(WGTSZS))

                if((NXJSLX0 >= 20) .and. (NXJSLX0 < 30)) read(1) (VC(m),m = 1,WGZS(WGTSZS))
                if((NXJSLX0 >= 30) .and. (NXJSLX0 < 40)) read(1) (KWT(:,m),m = 1,WGZS(WGTSZS))
                if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) read(1) (GAMMAT(m),RETHETA2(m),m = 1,WGZS(WGTSZS))
                close(1)
            endif

        else
            !use existed flow variables    
        endif

    endif

    !SA ??????????  为什么不初始化湍流粘性系数

    !KW model 初始化湍流粘性系数
    if((NXJSLX0 >= 30) .and. (NXJSLX0 < 40)) then			
        do m = 1,WGZS(WGTSZS)
            if(NXJSLX == 30) then
                TMin = 1.
            else
                Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
                CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)
                Tao1 = 500.*CMu/(YSBL(1,m)*KWT(2,m)*DWMZXJL(m)*LNS*DWMZXJL(m)*LNS)
                Tao3 = (dsqrt(KWT(1,m)))/(CMu_KW*KWT(2,m)*DWMZXJL(m)*LNS)
                TaoA = dmax1(Tao1,2.*Tao3)
                F2 = dtanh(TaoA*TaoA)
                TMin = dmin1(dble(1),A1_KW*LNS*KWT(2,m)/F2/WQD(m))
            endif

            TLNX(m) = TMin*YSBL(1,m)*KWT(1,m)/KWT(2,m)      !湍流粘性系数
            TLNX(m) = dmin1(TLNX(m),dble(1.E+5))
        enddo
    endif

    if(SFXS /= 0 .and. SSJBS == SSJBS0+1 .and. SSJBS > DCDDCS) then
        open(1,file = './Input/XuSuan/UnstPara',form = 'unformatted')         !续算
        do i = 1,JDZS(WGTSZS)
            read(1) ZB_JD1(:,i),ZB_JD2(:,i)
            VGRDNOD(2,i) = (3*ZB_JD(2,i)-4*ZB_JD1(2,i)+ZB_JD2(2,i))/2./DTREAL      !节点运动速度
            VGRDNOD(3,i) = (3*ZB_JD(3,i)-4*ZB_JD1(3,i)+ZB_JD2(3,i))/2./DTREAL
            VGRDNOD(4,i) = (3*ZB_JD(4,i)-4*ZB_JD1(4,i)+ZB_JD2(4,i))/2./DTREAL
        enddo
        do m = 1,WGZS(WGTSZS)   !读取网格体积
            read(1) WGTJ1(m),WGTJ2(m)
        enddo
        do m = 1,WGZS(WGTSZS)   !读取流场变量
            read(1) YSBL1(:,m),YSBL2(:,m)
        enddo
        if((NXJSLX >= 20) .and. (NXJSLX < 30)) then !SA模型
            do m = 1,WGZS(WGTSZS)
                read(1) VC1(m),VC2(m)
            enddo
        endif
        if((NXJSLX >= 30) .and. (NXJSLX < 40)) then !SST模型
            do m = 1,WGZS(WGTSZS)
                read(1) KWT1(:,m),KWT2(:,m)
            enddo
        endif
        if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) then !转捩模型
            do m = 1,WGZS(WGTSZS)
                read(1) GAMMAT1(m),RETHETA21(m),GAMMAT2(m),RETHETA22(m)
            enddo
        endif
        close(1)
    elseif(SSJBS > DCDDCS) then
        do i = 1,JDZS(WGTSZS)
            VGRDNOD(2,i) = (3*ZB_JD(2,i)-4*ZB_JD1(2,i)+ZB_JD2(2,i))/2./DTREAL      !节点运动速度
            VGRDNOD(3,i) = (3*ZB_JD(3,i)-4*ZB_JD1(3,i)+ZB_JD2(3,i))/2./DTREAL
            VGRDNOD(4,i) = (3*ZB_JD(4,i)-4*ZB_JD1(4,i)+ZB_JD2(4,i))/2./DTREAL
        enddo
        !ZB_JD1,ZB_JD2,WGTJ1, ... 使用上一步的值
    endif

    if(SSJBS == 1) then    !非定常力系数文件
        !ZCX
        !构型气动力
        open(1,file = './Output/Force_T.plt')
        if(SSJBS==1) then
            if(NXJSLX == 0) write(1,*) 'variables=Time,CL,CD,CC,CM'
            if(NXJSLX > 0) write(1,*) 'variables=Time,CL,CD,CC,CM,CDP,CDF'
        endif
        close(1)

        !部件气动力
        head='./Output/Force_BJ_T_'
        tail='.plt'
        do k=1,BJZS_WM
            write(k_string,"(I2)")k
            k_string=adjustl(k_string)
            Force_BJ_T = trim(head)//trim(k_string)//trim(tail)
            open(40,file=Force_BJ_T,status='replace')
            if(SSJBS==1) then
                if(NXJSLX == 0) write(40,*) 'variables=Time,CL,CD,CC,CM'
                if(NXJSLX > 0) write(40,*) 'variables=Time,CL,CD,CC,CM,CDP,CDF'
            endif
            close(40)
        enddo
    endif

    QTIDU(:,:,:) = 0; XZQ(:,:) = 1  !赋初值

    iMax_Ru = 0
    iMin_Ru = 0
    iMax_P  = 0
    iMin_P  = 0
    iLimit_RuP = 0
    iLimit_CFL = 0

    close(201)
    end subroutine FlowInitial
