
    !计算无粘通量项
    !输入为面编号nf，输出为流出该面的无粘通量flux(1-5)
    subroutine InviscidFlux(nf,flux)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf
    real*8 Qf(5),QfR(5),QfL(5) !Qf原始变量(面心)
    real*8 dS,fxsl(2:4),VgrdF(2:4),flux(5)
    integer m,n,kj

    VgrdF(:) = 0.
    if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)

    fxsl(:) = FXSL_MX(:,nf)
    dS = .slqm. fxsl(:); fxsl(:) = fxsl(:)/dS       !单位化

    !重构面两侧的流场参数,输入XZQ和QTIDU,调用返回的是QfR和QfL
    call BiasExtapolat(nf,QfL,QfR)

    !中心格式处理边界
    if(MLJWG(2,nf) < 0) then 
        call Central(fxsl,QfL,QfR,VgrdF,flux)

    !Roe格式和低速预处理的Roe格式，只有Roe格式有预处理
    elseif(YFGSLX < 20) then
        if(SFYCL == 0) call Roe(fxsl,QfL,QfR,VgrdF,flux)
        if(SFYCL == 1) call PreRoe(dS,fxsl,QfL,QfR,VgrdF,flux)

    !FVS类格式
    elseif(YFGSLX < 30) then
        if(YFGSLX == 20) call Steger_Warming(fxsl,QfL,QfR,VgrdF,flux)    !Steger-Warming
        if(YFGSLX == 21) call VanLeer_Hanel(fxsl,QfL,QfR,VgrdF,flux)     !Hanel修正后的Van Leer

    !AUSM类格式
    elseif(YFGSLX < 40) then
        if(YFGSLX < 33)then
            call AUSM(fxsl,QfL,QfR,VgrdF,flux)  !AUSM+/AUSM+_up
        else
            call AUSMDV(fxsl,QfL,QfR,VgrdF,flux)
        endif

    !HLL类格式
    elseif(YFGSLX < 50) then                         
        if(YFGSLX == 40) call HLLE(fxsl,QfL,QfR,VgrdF,flux)  !HLLE
    
    !!Roe(Liao)
    !elseif(YFGSLX < 60) then
    !    call Roe_Liao(fxsl,QfL,QfR,VgrdF,flux)

    else
        write(*,*) 'Wrong YFGSLX specified.'
        stop -1

    endif

    !千万别忘记乘以面积
    flux(:) = dS*flux(:)
    end subroutine InviscidFlux
