

    !计算流场格心处的梯度
    !用Green-Gauss法求解每个体网格格心处的梯度：原始变量梯度QTIDU(1-5,2-4,m),温度梯度TTIDU(2-4,m)
    subroutine CalGradient_Cell()
    use MODULE_CFD
    implicit none
    integer i,j,k,m,kj,n,nk,m2,mf,neibSum,neib(500)     !定义变量
    real*8 QDeriv(2:4,5),TDeriv(2:4)   !QDeriv(:,i)表示变量i的空间导数
    real*8 ss,dS,weit,weitSum,vctr(2:4),vctr1(2:4),vctr2(2:4)

    mf = 1     !是1/否0包括共节点的所有网格

    if(YFPZCG <= 4) then      !采用Green-Gauss法求解格心处的梯度QDeriv,TDeriv
        !$OMP PARALLEL DO PRIVATE(QDeriv,TDeriv) NUM_THREADS(JCZS)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle
            call Gradient_GG(m,QDeriv,TDeriv)   !Green-Gauss方法

            do kj = 1,5
                QTIDU(:,kj,m) = QDeriv(:,kj)
            enddo
            TTIDU(:,m) = TDeriv(:)
        enddo
        !$OMP END PARALLEL DO
    endif

    !处理嵌套网格的内部边界,采用距离加权的插值
    !$OMP PARALLEL DO PRIVATE(m2,n,weit,weitSum,QDeriv,TDeriv) NUM_THREADS(JCZS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        m2 = SFKY_WG(m)-1; if(m2 <= 0) cycle

        !QDeriv(:,:) = 0; TDeriv(:) = 0; weitSum = 0 !赋初值
        !if(SFKY_WG(m2) == 0) then
        !    weit = 1./(.slqm. (ZB_GX(:,m)-ZB_GX(:,m2))); weitSum = weit
        !    QDeriv(:,:) = QTIDU(:,:,m2)*weit
        !    TDeriv(:) = TTIDU(:,m2)*weit
        !endif
        !
        !do j = WGSYMXH(m2-1)+1,WGSYMXH(m2)   !贡献单元的邻居如果可用
        !    n = WGSYLJ(j); if(n < 0) cycle; if(SFKY_WG(n) /= 0) cycle
        !
        !    weit = 1./(.slqm. (ZB_GX(:,m)-ZB_GX(:,n))); weitSum = weitSum+weit
        !    QDeriv(:,:) = QDeriv(:,:)+QTIDU(:,:,n)*weit
        !    TDeriv(:) = TDeriv(:)+TTIDU(:,n)*weit
        !enddo
        !do j = WGSYMXH(m-1)+1,WGSYMXH(m)       !当前网格的邻居如果可用
        !    n = WGSYLJ(j); if(n < 0) cycle; if(SFKY_WG(n) /= 0) cycle
        !
        !    weit = 1./(.slqm. (ZB_GX(:,m)-ZB_GX(:,n))); weitSum = weitSum+weit
        !    QDeriv(:,:) = QDeriv(:,:)+QTIDU(:,:,n)*weit
        !    TDeriv(:) = TDeriv(:)+TTIDU(:,n)*weit
        !enddo
        !
        !QTIDU(:,:,m) = QDeriv(:,:)/weitSum
        !TTIDU(:,m) = TDeriv(:)/weitSum

        QTIDU(:,:,m) = 0
        TTIDU(:,m) = 0
    enddo
    !$OMP END PARALLEL DO

    end subroutine CalGradient_Cell



    !采用Green-Gauss法求解格心处的梯度QDeriv,TDeriv
    !输入为体网格编号m，输出为格心各原始变量梯度 QDeriv(2-4,1-5) 和温度梯度 TDeriv(2-4)
    subroutine Gradient_GG(m,QDeriv,TDeriv)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: m   !定义变量
    real*8 sig,Tf
    real*8 gxzb(2:4),Qf(5),QDeriv(2:4,5),TDeriv(2:4)   !QDeriv(:,i)表示变量i的空间导数
    integer j,kj,kj2,nf

    QDeriv(:,:) = 0.; TDeriv(:) = 0.    !赋初值
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j)

        if(YFPZCG == 3) then      !将格心参数平均到公共面面心
            if(MLJWG(2,nf) < 0) then
                call GhostCell(nf,gxzb,Qf)    !计算虚网格格心坐标gxzb和流场参数Qgx(此处用Qf代替)
                do kj = 1,5
                    Qf(kj) = (YSBL(kj,m)+Qf(kj))/2.
                enddo
            else
                call RECONSTRFACPARA(nf,Qf)
            endif

        else                                     !将公共面的节点平均来得到面心值
            call Qf_Node(nf,Qf)
        endif
        Tf = GAMMA_NS*Qf(5)/Qf(1)

        sig = dble(1); if(m == MLJWG(2,nf)) sig = -sig  !符号变量
        do kj = 1,5
            do kj2 = 2,4
                QDeriv(kj2,kj) = QDeriv(kj2,kj)+sig*Qf(kj)*FXSL_MX(kj2,nf)  !求和
            enddo
        enddo
        do kj2 = 2,4
            TDeriv(kj2) = TDeriv(kj2)+sig*Tf*FXSL_MX(kj2,nf)  !求和
        enddo
    enddo

    QDeriv(:,:) = QDeriv(:,:)/WGTJ(m)
    TDeriv(:) = TDeriv(:)/WGTJ(m)
    end subroutine Gradient_GG
