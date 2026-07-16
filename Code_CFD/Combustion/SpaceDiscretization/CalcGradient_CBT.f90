
    !计算流场格心处的梯度
    !用Green-Gauss法求解每个体网格格心处的梯度：原始变量梯度QTIDU(1-5,2-4,m),温度梯度TTIDU(2-4,m)
    subroutine CalGradient_Cell_CBT()
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer i,j,k,m,kj,n,nk,m2,mf,neibSum,neib(500)     !定义变量
    real*8 QDeriv(2:4,5),TDeriv(2:4)
    real*8 SDeriv(2:4,ZFGS),ZLFSDeriv(2:4,ZFGS)   !QDeriv(:,i)表示变量i的空间导数
    real*8 ss,dS,weit,weitSum,vctr(2:4),vctr1(2:4),vctr2(2:4)

    mf = 1     !是1/否0包括共节点的所有网格

    if(YFPZCG <= 4) then      !采用Green-Gauss法求解格心处的梯度QDeriv,TDeriv,SDeriv
        
        !$OMP PARALLEL DO PRIVATE(QDeriv,TDeriv,SDeriv,ZLFSDeriv) NUM_THREADS(JCZS)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            
            if(SFKY_WG(m) /= 0) cycle
            call Gradient_GG_CBT(m,QDeriv,TDeriv,SDeriv,ZLFSDeriv)   !Green-Gauss方法

            do kj = 1,5
                QTIDU(:,kj,m) = QDeriv(:,kj)
            enddo
            TTIDU(:,m) = TDeriv(:)
            
            do kj = 1,ZFGS
                STIDU(:,kj,m) = SDeriv(:,kj)
            end do
            
            do kj=1,ZFGS
                ZLFSTIDU(2:4,kj,m) = ZLFSDeriv(2:4,kj)
            enddo
            
        enddo
        !$OMP END PARALLEL DO
    endif

    !!处理嵌套网格的内部边界,采用距离加权的插值
    !!$OMP PARALLEL DO PRIVATE(m2,n,weit,weitSum,QDeriv,TDeriv) NUM_THREADS(JCZS)
    !do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
    !    m2 = SFKY_WG(m)-1 
    !    if(m2 <= 0) cycle
    !
    !    QTIDU(:,:,m) = 0.d0
    !    TTIDU(:,m) = 0.d0
    !    STIDU(:,:,m) = 0.d0
    !enddo
    !!$OMP END PARALLEL DO

    end subroutine 



    !采用Green-Gauss法求解格心处的梯度QDeriv,TDeriv(目前只支持面心平均)
    !输入为体网格编号m，输出为格心各原始变量梯度 QDeriv(2-4,1-5) 和温度梯度 TDeriv(2-4)
    subroutine Gradient_GG_CBT(m,QDeriv,TDeriv,SDeriv,ZLFSDeriv)
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    integer, intent (in) :: m   !定义变量
    real*8 sig,Tf,RhoR
    real*8 gxzb(2:4),QDeriv(2:4,5),TDeriv(2:4),SDeriv(2:4,ZFGS),ZLFSDeriv(2:4,ZFGS)   !QDeriv(:,i)表示变量i的空间导数
    integer j,kj,kj2,nf
    real*8 :: Qf(5+ZFGS),QfZLFS(ZFGS)
    

    QDeriv(:,:) = 0.d0
    TDeriv(:)   = 0.d0
    SDeriv(:,:) = 0.d0
    ZLFSDeriv(:,:) =0.d0    !赋初值
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j)

        if(YFPZCG == 3) then      !将格心参数平均到公共面面心
            if(MLJWG(2,nf) < 0) then
                call GhostCell_CBT(nf,gxzb,Qf)    !计算虚网格格心坐标gxzb和流场参数Qgx(此处用Qf代替)
                do kj = 1,5
                    Qf(kj) = (YSBL(kj,m)+Qf(kj))/2.d0
                enddo
                do kj = 6,ZFGS+5
                    Qf(kj) = (ZFBL(kj-5,m)+Qf(kj))/2.d0
                enddo
            else
                call RECONSTRFACPARA_CBT(nf,Qf)
            endif
            
        elseif(YFPZCG==4)then
            call Qf_Node_CBT(nf,Qf)

        elseif(YFPZCG==1) then
            return
            
        else
            write(*,*)"There is something wrong with YFPZCG!!!!!!!!!!!"
            stop
            
        endif

        !保证组分加和与总体密度相等
        if(ZFGS>1) Qf(5+ZFGS)=Qf(1)-sum(Qf(6:4+ZFGS))
        
        ! 计算温度
        RhoR = Vecdot(Qf(6:5+ZFGS),QTCS(1:ZFGS),ZFGS)
        Tf = Qf(5)/RhoR
        ! 计算组分质量分数
        QfZLFS(1:ZFGS)=Qf(6:5+ZFGS)/Qf(1)

        sig = dble(1)
        if(m == MLJWG(2,nf)) sig = -sig  !符号变量
        
        do kj = 1,5
            do kj2 = 2,4
                QDeriv(kj2,kj) = QDeriv(kj2,kj)+sig*Qf(kj)*FXSL_MX(kj2,nf)  !求和
            enddo
        enddo
        
        do kj2 = 2,4
            TDeriv(kj2) = TDeriv(kj2)+sig*Tf*FXSL_MX(kj2,nf)  !求和
        enddo
        
        do kj = 6,5+ZFGS
            do kj2 = 2,4
                SDeriv(kj2,kj-5) = SDeriv(kj2,kj-5)+sig*Qf(kj)*FXSL_MX(kj2,nf)  !求和
            enddo
        enddo 
        
        do kj= 1,ZFGS
            do kj2= 2,4
                ZLFSDeriv(kj2,kj) =ZLFSDeriv(kj2,kj)+sig*QfZLFS(kj)*FXSL_MX(kj2,nf)
            enddo
        enddo
        
    enddo

    QDeriv(:,:) = QDeriv(:,:)/WGTJ(m)
    TDeriv(:)   = TDeriv(:)/WGTJ(m)
    SDeriv(:,:) = SDeriv(:,:)/WGTJ(m)
    ZLFSDeriv(:,:) = ZLFSDeriv(:,:)/WGTJ(m)
    
    end subroutine 