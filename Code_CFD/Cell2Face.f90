
    !面心两侧迎风偏置重构,输入XZQ和QTIDU,调用返回的是QfR、QfL
    subroutine BiasExtapolat(nf,QfL,QfR)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf
    real*8 Qf(5),QfR(5),QfL(5)
    integer m,n,jn,kj,kj2

    m = MLJWG(1,nf); n = MLJWG(2,nf)

    !边界面
    if(n < 0) then  
        call BoundaryTreat(nf,Qf)
        QfL(:) = Qf(:); QfR(:) = Qf(:)
        return
    endif

    !嵌套网格边界处理,直接降为一阶
    if((SFKY_WG(m) /= 0) .or. (SFKY_WG(n) /= 0)) then  
        QfL(:) = YSBL(:,m); QfR(:) = YSBL(:,n)  !边界上面左、右值相等
        return
    endif

    !一阶精度
    if(YFPZCG == 1) then    
        QfL(:) = YSBL(:,m); QfR(:) = YSBL(:,n)
        return
    endif

    !计算矢径与梯度的乘积Qf
    if(YFPZCG > 2) then
        do kj = 1,5
            Qf(kj) = QTIDU(:,kj,m) .sldj. (ZB_MX(:,nf)-ZB_GX(:,m))  !矢量点积
            QfL(kj) = YSBL(kj,m)+XZQ(kj,m)*Qf(kj)                   !面心左值

            Qf(kj) = QTIDU(:,kj,n) .sldj. (ZB_MX(:,nf)-ZB_GX(:,n))  !矢量点积
            QfR(kj) = YSBL(kj,n)+XZQ(kj,n)*Qf(kj)                   !面心右值
            
            !Test
            !QfL(kj) = min(max(QfL(kj),min(YSBL(kj,m),YSBL(kj,n))),max(YSBL(kj,m),YSBL(kj,n)))
            !QfR(kj) = min(max(QfR(kj),min(YSBL(kj,m),YSBL(kj,n))),max(YSBL(kj,m),YSBL(kj,n)))
        enddo

        if(QfL(1) <= 0 .or. QfL(5) <= 0) then
            QfL(1:5) = YSBL(1:5,m)
            iLimit_RuP = iLimit_RuP + 1
        endif

        if(QfR(1) <= 0 .or. QfR(5) <= 0) then
            QfR(1:5) = YSBL(1:5,n)
            iLimit_RuP = iLimit_RuP + 1
        endif
    endif
    end subroutine BiasExtapolat



    !面心参数计算,调用返回的是Qf
    !输入每个网格m各个面的编号nf,通过该面nf两侧的网格m和n,通过距离加权平均来计算交界面面心的流场参数
    !返回值为该面nf面心的原始变量流场参数Qf
    subroutine RECONSTRFACPARA(nf,Qf)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf
    real*8 cc,dism,disn,dmin,dddd,djmin,d
    real*8 fxsl(2:4),Qf(5)
    real*8 ATemp(2:4),BTemp(2:4),CTemp(2:4),DTemp(2:4)
    integer i,j,k,m,n,nd,kj,kj2,ng,ng1,ng2
    integer neibSum,neib(200)

    m = MLJWG(1,nf); n = MLJWG(2,nf)

    !边界面
    if(n < 0) then
        call BoundaryTreat(nf,Qf)
        return
    endif

    dism = .slqm. (ZB_MX(:,nf)-ZB_GX(:,m))
    disn = .slqm. (ZB_MX(:,nf)-ZB_GX(:,n))

    d = 1.d0 /(dism+disn)

    do kj = 1,5
        Qf(kj) = (disn*YSBL(kj,m)+dism*YSBL(kj,n)) * d
    enddo
    end subroutine RECONSTRFACPARA


