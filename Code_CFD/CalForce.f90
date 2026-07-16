

    !计算流体力参数并输出
    !CKCD参考长度,CKMJ参考面积,SLXS升力系数,ZLXS阻力系数,LJXS(2:4)力矩系数
    !LTLXS_P(2:4)流体力系数(压力,三个坐标轴方向),LTLJXS_P(2:4)流体力矩系数(压力产生的力矩,三个坐标轴方向)
    !LTLXS_F(2:4)流体力系数(摩擦力,三个坐标轴方向),LTLJXS_F(2:4)流体力矩系数(摩擦力矩,三个坐标轴方向)
    !LJZZB1(2:4)和LJZZB2(2:4)为给定的力矩轴,由第一个点指向第二个点,对该轴的力矩满足右手规则,如(0,0,0)和(1,0,0)表示对x轴的力矩且抬头为正


    !赵承熙修改，2014/7/6
    subroutine CalForce()
    use MODULE_CFD
    implicit none
    integer i,j,k,m,kj,mb,nf,ks

    !状态变量：ds网格面积；ftr无量纲粘性系数；Pwall壁面无量纲压力；Tm无量纲温度
    real*8 dS,ftr,PWall,Tm,CMu,Cmx,Cmy,Cmz

    !临时变量用存储：lxs_temp当前网格力系数；ljxs_temp当前网格力矩系数；fxsl当前面法向矢量；
    real*8 lxs_temp(2:4),ljxs_temp(2:4),fxsl(2:4),vctrT(2:4),VgrdF(2:4)

    !力的总系数
    real*8 LTLXS(2:4,BJZS_WM),LTLJXS(2:4,BJZS_WM),LTLXS_all(2:4),LTLJXS_all(2:4)

    !定义各部件的力系数
    real*8  LJXS_BJ(BJZS_WM),SLXS_BJ(BJZS_WM),ZLXS_BJ(BJZS_WM),CLXS_BJ(BJZS_WM),ZLXS_BJ_P(BJZS_WM),ZLXS_BJ_F(BJZS_WM)


    
    !首先计算三个坐标轴方向的力系数和力矩系数
    LTLXS_P(:,:) = 0.; LTLJXS_P(:,:) = 0.
    LTLXS_F(:,:) = 0.; LTLJXS_F(:,:) = 0.
    LTLXS(:,:) = 0.; LTLJXS(:,:) = 0.
    LTLXS_all(:) = 0.; LTLJXS_all(:) = 0.

    !压力产生的力
    do k = 1,BJZS_WM
        lxs_temp(:) = 0.; ljxs_temp(:) = 0.

        !$OMP PARALLEL DO PRIVATE(m,nf,fxsl,PWall) REDUCTION(+:lxs_temp,ljxs_temp) NUM_THREADS(JCZS)
        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)

            !寻找当前体网格对应的壁面网格编号
            m = WG_BJDYWG(mb); if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                nf = WGSYM(j); if(MLJWG(2,nf) == -k) exit
            enddo

            fxsl(:) = FXSL_MX(:,nf)
            if(SFKY_M(nf) /= 0) cycle
            PWall = 2./LLMHS/LLMHS*(YSBL(5,m)-1./GAMMA_NS)

            !计算壁面力
            do kj = 2,4
                lxs_temp(kj) = lxs_temp(kj)+PWall*fxsl(kj)
            enddo

            !计算壁面力矩
            ljxs_temp(2) = ljxs_temp(2)+PWall*(fxsl(4)*ZB_MX(3,nf)-fxsl(3)*ZB_MX(4,nf))
            ljxs_temp(3) = ljxs_temp(3)+PWall*(fxsl(2)*ZB_MX(4,nf)-fxsl(4)*ZB_MX(2,nf))
            ljxs_temp(4) = ljxs_temp(4)+PWall*(fxsl(3)*ZB_MX(2,nf)-fxsl(2)*ZB_MX(3,nf))
        enddo
        !$OMP END PARALLEL DO

        !得到各部件力和力矩
        LTLXS_P(:,k) = LTLXS_P(:,k)+lxs_temp(:)
        LTLJXS_P(:,k) = LTLJXS_P(:,k)+ljxs_temp(:)
    enddo

    !摩擦产生的力
    if(NXJSLX > 0) then		!NS EQ.
        do k = 1,BJZS_WM
            lxs_temp(:) = 0.; ljxs_temp(:) = 0.

            !$OMP PARALLEL DO PRIVATE(m,nf,vctrT,dS,Tm,CMu,ftr) REDUCTION(+:lxs_temp,ljxs_temp) NUM_THREADS(JCZS)
            do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
                
                !寻找当前体网格对应的壁面网格编号
                m = WG_BJDYWG(mb); if(SFKY_WG(m) /= 0) cycle
                do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                    nf = WGSYM(j); if(MLJWG(2,nf) == -k) exit
                enddo
                if(j > WGSYMXH(m)) write(*,*) 'Something wrong on boundary:',k
                if(SFKY_M(nf) /= 0) cycle

                !计算切向速度的梯度vctrT和摩擦系数ftr
                !查找格心对应的壁面网格，计算网格移动速度VgrdF(仅对非定常情况)
                if(SSJBS > DCDDCS)then
                    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                        nf = WGSYM(j)
                        if(MLJWG(2,nf) == -k) exit 
                    enddo
                    call Vgrdf_Node(nf,VgrdF)
                else
                    VgrdF(:)=0.
                endif
                
                !速度梯度=速度/网格点到物面最小距离（修改：流场速度-壁面速度）
                vctrT(:) =(YSBL(2:4,m)-VgrdF(2:4))/DWMZXJL(m)
                dS = .slqm. FXSL_MX(:,nf)      !网格面法向矢量求模
                Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)   !计算无量纲温度

                CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110) !Sutherland公式计算粘性系数

                !粘性系数无量纲化
                !if(NXJSLX < 10) ftr = 2./LLMHS/LLMHS*CMu*dS/LNS    !层流
                !if(NXJSLX >= 20) ftr = 2./LLMHS/LLMHS*(TLNX(m)+CMu)*dS/LNS !湍流
                ftr = 2./LLMHS/LLMHS*CMu*dS/LNS          !壁面上TLNX == 0   !Liao

                !计算得到摩擦力
                do kj = 2,4
                    vctrT(kj) = ftr*vctrT(kj)
                enddo

                do kj = 2,4
                    lxs_temp(kj) =  lxs_temp(kj)+vctrT(kj)
                enddo

                ljxs_temp(2) = ljxs_temp(2)+(vctrT(4)*ZB_MX(3,nf)-vctrT(3)*ZB_MX(4,nf))
                ljxs_temp(3) = ljxs_temp(3)+(vctrT(2)*ZB_MX(4,nf)-vctrT(4)*ZB_MX(2,nf))
                ljxs_temp(4) = ljxs_temp(4)+(vctrT(3)*ZB_MX(2,nf)-vctrT(2)*ZB_MX(3,nf))
            enddo
            !$OMP END PARALLEL DO

            !得到各部件力和力矩
            LTLXS_F(:,k) = LTLXS_F(:,k)+lxs_temp(:)
            LTLJXS_F(:,k) = LTLJXS_F(:,k)+ljxs_temp(:)
        enddo
    endif
    !三个坐标轴方向的力系数和力矩系数计算完毕
    
    
    
    !其次计算升力系数SLXS(z方向)、压阻系数ZLXS_P(x方向)、摩阻系数ZLXS_F(x方向)和对给定力矩轴的矩LJXS
    !添加侧向力计算、各部件力系数计算
    SLXS = 0.; ZLXS_P = 0.; ZLXS_F = 0.; LJXS = 0.; CLXS=0.
    do k = 1,BJZS_WM

        !计算力系数：先部件，再加和
        SLXS_BJ(k) = (LTLXS_P(4,k)+LTLXS_F(4,k))*dcos(LLYJ)-(LTLXS_P(2,k)+LTLXS_F(2,k))*dsin(LLYJ)
        ZLXS_BJ_P(k)=LTLXS_P(4,k)*dsin(LLYJ)*dcos(LLCHJ)+LTLXS_P(2,k)*dcos(LLYJ)*dcos(LLCHJ)-LTLXS_P(3,k)*dsin(LLCHJ)
        ZLXS_BJ_F(k)=LTLXS_F(4,k)*dsin(LLYJ)*dcos(LLCHJ)+LTLXS_F(2,k)*dcos(LLYJ)*dcos(LLCHJ)-LTLXS_F(3,k)*dsin(LLCHJ)
        ZLXS_BJ(k) =ZLXS_BJ_F(k)+ZLXS_BJ_P(k)
        CLXS_BJ(K) =((LTLXS_F(4,k)+LTLXS_P(4,k))*dsin(LLYJ)*dsin(LLCHJ)+(LTLXS_F(2,k)+LTLXS_P(2,k))*dcos(LLYJ))*dsin(LLCHJ)+(LTLXS_F(3,k)+LTLXS_P(3,k))*dcos(LLCHJ)  ! Liao
        SLXS = SLXS+SLXS_BJ(k)
        ZLXS_P = ZLXS_P+ZLXS_BJ_P(k)
        ZLXS_F = ZLXS_F+ZLXS_BJ_F(k)
        CLXS = CLXS+CLXS_BJ(K)

        !计算力矩系数：先部件，再加和
        Cmx = (LTLJXS_P(2,k)+LTLJXS_F(2,k))-((LTLXS_P(4,k)+LTLXS_F(4,k))*LJZZB2(3)-(LTLXS_P(3,k)+LTLXS_F(3,k))*LJZZB1(4))
        Cmy = (LTLJXS_P(3,k)+LTLJXS_F(3,k))-((LTLXS_P(2,k)+LTLXS_F(2,k))*LJZZB2(4)-(LTLXS_P(4,k)+LTLXS_F(4,k))*LJZZB1(2))
        Cmz = (LTLJXS_P(4,k)+LTLJXS_F(4,k))-((LTLXS_P(3,k)+LTLXS_F(3,k))*LJZZB2(2)-(LTLXS_P(2,k)+LTLXS_F(2,k))*LJZZB1(3))
        LJXS_BJ(k) = Cmx*(LJZZB2(2)-LJZZB1(2))+Cmy*(LJZZB2(3)-LJZZB1(3))+Cmz*(LJZZB2(4)-LJZZB1(4))
        LJXS = LJXS+LJXS_BJ(k)

    enddo

    dS = .slqm. (LJZZB1(:)-LJZZB2(:))
    LJXS = LJXS/dS
    LJXS_BJ(:)= LJXS_BJ(:)/dS
    ZLXS = ZLXS_P+ZLXS_F
    !升力系数SLXS(z方向)、压阻系数ZLXS_P(x方向)、摩阻系数ZLXS_F(x方向)和对给定力矩轴的矩LJXS计算完毕


    !进行力系数的无量纲化
    do k = 1,BJZS_WM
        do kj = 2,4
            LTLXS_P(kj,k) = LTLXS_P(kj,k)/CKMJ
            LTLJXS_P(kj,k) = LTLJXS_P(kj,k)/CKMJ/CKCD
            LTLXS_F(kj,k) = LTLXS_F(kj,k)/CKMJ
            LTLJXS_F(kj,k) = LTLJXS_F(kj,k)/CKMJ/CKCD
        enddo
        LTLXS(:,k)=LTLXS_P(:,k)+LTLXS_F(:,k)
        LTLJXS(:,k)=LTLJXS_P(:,k)+LTLJXS_F(:,k)

        LTLXS_all(:)=LTLXS_all(:)+LTLXS(:,k)
        LTLJXS_all(:)=LTLJXS_all(:)+LTLXS(:,k)
    enddo

    !力系数的无量纲化
    SLXS = SLXS/CKMJ; ZLXS = ZLXS/CKMJ; CLXS=CLXS/CKMJ; LJXS = LJXS/CKMJ/CKCD
    ZLXS_P = ZLXS_P/CKMJ; ZLXS_F = ZLXS_F/CKMJ    
    SLXS_BJ(:) = SLXS_BJ(:)/CKMJ; ZLXS_BJ(:) = ZLXS_BJ(:)/CKMJ; CLXS_BJ(:) = CLXS_BJ(:)/CKMJ; LJXS_BJ(:) = LJXS_BJ(:)/CKMJ/CKCD
    
    !输出结果
    call Force_record(LTLXS,LTLJXS,LJXS_BJ,SLXS_BJ,ZLXS_BJ,CLXS_BJ,ZLXS_BJ_P,ZLXS_BJ_F,LTLXS_all,LTLJXS_all)
    end subroutine CalForce

    
    
    
    
    
    
    
    !输出气动力参数
    subroutine Force_record(LTLXS,LTLJXS,LJXS_BJ,SLXS_BJ,ZLXS_BJ,CLXS_BJ,ZLXS_BJ_P,ZLXS_BJ_F,LTLXS_all,LTLJXS_all)
    use MODULE_CFD
    implicit none

    !力的总系数
    real*8 LTLXS(2:4,BJZS_WM),LTLJXS(2:4,BJZS_WM),LTLXS_all(2:4),LTLJXS_all(2:4)
    
    !定义各部件的力系数
    real*8  LJXS_BJ(BJZS_WM),SLXS_BJ(BJZS_WM),ZLXS_BJ(BJZS_WM),CLXS_BJ(BJZS_WM),ZLXS_BJ_P(BJZS_WM),ZLXS_BJ_F(BJZS_WM)
    integer::k
    character*100 k_string,Force_BJ,tail,head
    logical::alive

    !输出气动力数据
    !文件CompInfo.dat
    open(1,file = './Output/CompInfo.dat',position = 'append')
    if(XSJBS == 0)  write(1,"(//2X,' ****** The real timestep number =',I6)") SSJBS
    if(NXJSLX == 0) write(1,"(5X,'Total    CL=',E16.9,3X,'CD=',E16.9,3X,'CM=',E16.9,3X,'CC=',E16.9)") SLXS,ZLXS,LJXS,CLXS
    if(NXJSLX > 0) write(1,"(5X,'Total    CL=',E16.9,3X,'CD=',E16.9,3X,'CM=',E16.9,3X,'CC=',E16.9,3X,'CDP=',E16.9,3X,'CDF=',E16.9)") &
    SLXS,ZLXS,LJXS,CLXS,ZLXS_P,ZLXS_F
    close(1)

    !虚时间步数为0时，不输出结果
    if(XSJBS /= 0)then

        !构型气动力
        open(4000,file = './Output/Force.plt',position = 'append')
        if(NXJSLX == 0) write(4000,"(I7,4(2X,F18.11))") XSJBS,SLXS,ZLXS,CLXS,LJXS
        if(NXJSLX > 0) write(4000,"(I7,6(2X,F18.11))") XSJBS,SLXS,ZLXS,CLXS,LJXS,ZLXS_P,ZLXS_F
        close(4000)

        !部件气动力
        head='./Output/Force_BJ_'
        tail='.plt'
        do k=1,BJZS_WM
            write(k_string,"(I2)")k
            k_string=adjustl(k_string)
            Force_BJ = trim(head)//trim(k_string)//trim(tail)
            open(40,file=Force_BJ,position = 'append')
            if(NXJSLX == 0) write(40,"(I7,4(2X,F18.11))") XSJBS,SLXS_BJ(k),ZLXS_BJ(k),CLXS_BJ(k),LJXS_BJ(k)
            if(NXJSLX > 0) write(40,"(I7,6(2X,F18.11))") XSJBS,SLXS_BJ(k),ZLXS_BJ(k),CLXS_BJ(k),LJXS_BJ(k),ZLXS_BJ_P(k),ZLXS_BJ_F(k)
            close(40)
        enddo
    endif

    !非定常气动力（不是非定常计算不会输出该文件）
    if(XSJBS == 0 .and. SSJBS > 0) then
        !构型气动力
        open(1,file = './Output/Force_T.plt',position = 'append')
        if(NXJSLX == 0) write(1,"(5(F16.7,2X))") TOTAL_TIME,SLXS,ZLXS,CLXS,LJXS !*LLMHS   -DCDDCS)
        if(NXJSLX > 0) write(1,"(7(F16.7,2X))") TOTAL_TIME,SLXS,ZLXS,CLXS,LJXS,ZLXS_P,ZLXS_F
        close(1)

        !部件气动力
        head='./Output/Force_BJ_T_'
        tail='.plt'
        do k=1,BJZS_WM
            write(k_string,"(I2)")k
            k_string=adjustl(k_string)
            Force_BJ = trim(head)//trim(k_string)//trim(tail)
            open(40,file=Force_BJ,position = 'append')
            if(NXJSLX == 0) write(40,"(5(F16.7,2X))") TOTAL_TIME,SLXS_BJ(k),ZLXS_BJ(k),CLXS_BJ(k),LJXS_BJ(k)
            if(NXJSLX > 0) write(40,"(7(F16.7,2X))") TOTAL_TIME,SLXS_BJ(k),ZLXS_BJ(k),CLXS_BJ(k),LJXS_BJ(k),ZLXS_BJ_P(k),ZLXS_BJ_F(k)
            close(40)
        enddo
    endif
    end