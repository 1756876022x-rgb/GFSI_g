    ! 注意多边界条件时的定义
    subroutine InitCBT()
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none

    real*8 Cp,Tmp
    real*8,allocatable:: Tmp_Cp(:)
    integer i,m
    real*8,allocatable:: Qf(:)
    real*8 LLMD   !来流密度

    ! 1.读入相关参数(气体状态以及化学反应相关)****************************
    call ReadInfo_Chemical
    call ReadInfo_Therm

    ! 初始化来流质量分数（确保归一）
    Tmp = 0.d0
    do i = 1,ZFGS
        Tmp = Tmp + LLZFZLFS(i)
    end do
    LLZFZLFS(:) = LLZFZLFS(:)/Tmp


    ! 2.分配内存空间(CFD计算相关)**********************************
    allocate(ZFBL(ZFGS,WGZSZD))
    allocate(ZFBL_JD(ZFGS,JDZSZD))
    allocate(ZFBL_BD(ZFGS))
    allocate(ZFBL0(ZFGS,WGZSZD))
    if(.not. allocated(SHBL0)) allocate(SHBL0(5,WGZSZD))
    allocate(CZ_CBT(ZFGS,WGZSZD))
    allocate(STIDU(2:4,ZFGS,WGZSZD))      ! 组分梯度
    allocate(ZLFSTIDU(2:4,ZFGS,WGZSZD))      ! 组分质量分数梯度
    allocate(GGBL_CBT(ZFGS,WGZSZD))
    
    if(SFFL==0) allocate(YXYKBJZ(ZFGS,WGZSZD))        ! 源项雅可比矩阵

    allocate(ZDCZ_ZF(ZFGS),PJCZ_ZF1(ZFGS),PJCZ_ZF2(ZFGS))
    allocate(XZQ_CBT(ZFGS,WGZSZD))
    XZQ_CBT(1:ZFGS,1:WGZSZD)=0.d0

    ! 分配函数的一个局部变量，将来需要更改
    allocate(TmP_Cp(ZFGS))
    

    ! 3.定义无量纲特征变量，多边界条件的时候，以第一个边界参数为基准(这里特别注意无量纲方法)**********************
    ! 定义气体参数

    ! 初始化气体常数(第一次无量纲，用于求特征Gamma，后面需修改)
    do i = 1,ZFGS
        QTCS(i) = PSQTCS / MERZL(i)
    end do
    CKQTCS = Vecdot(LLZFZLFS(1:ZFGS),QTCS(1:ZFGS),ZFGS)     ! 参考气体常数
    QTCS(:) = QTCS(:)/CKQTCS                                !气体常数的无量纲化

    ! 计算Cp(第一次无量纲，用于求特征Gamma)
    CKWD = 1.d0                                             ! 计算Cp之前将CKWD取为1
    do i = 1,ZFGS
        call Cp_calc(i,LLWD,Tmp_Cp(i))
    end do
    Cp = Vecdot(LLZFZLFS(1:ZFGS),Tmp_Cp(1:ZFGS),ZFGS)
    
    !! &*&*&重新修改热力学参数 主要是考察温度计算！！！
    !do i = 1,ZFGS
    !    RLXXS(1,1:4,i) = Tmp_Cp(i)/QTCS(i)
    !    RLXXS(2:7,1:4,i) = 0.d0
    !end do 
    !! &*&*&重新Mod 主要是考察温度计算！！！
    
    ! 特征Gamma
    TZGamma = Cp/(Cp-1.d0)
    ! 对气体常数和Cp重新无量纲
    QTCS(:) = QTCS(:)/TZGamma
    Tmp_Cp(:)=Tmp_Cp(:)/TZGamma
    Cp=Cp/TZGamma

    CKWD = LLWD                                             ! 参考温度
    CKYS = dsqrt(TZGamma*CKQTCS*CKWD)                       ! 参考音速
    CKMD = LLYQ/(CKQTCS*CKWD)                               ! 参考密度
    
    
    ! 4.指定无量纲的边界条件(注意多边界的处理)  下面的只适用于单边界的计算问题*******************
    W_BD(1)   = 1.D0
    W_BD(2:4) = UVW_Inf(1:3)
    W_BD(5)   = 1.D0/TZGamma 
    ZFBL_BD(1:ZFGS) = W_BD(1)*LLZFZLFS(1:ZFGS)
    do i = 1,ZFGS
        if(ZFBL_BD(i)<Min_Chem) ZFBL_BD(i) = Min_Chem     !防止方程里出现0
    end do
    
    !初始化来流粘性系数
    allocate(Qf(5+ZFGS))
    Qf(1:5)=W_BD(1:5)
    Qf(6:5+ZFGS)=ZFBL_BD(1:ZFGS)
    call Viscosity_parameter_CBT(Qf,LLWD,LLNXXS,tmp)
    
    !初始化雷诺数（对于化学反应流动，完全气体的计算方式并不正确）
    LLMD=LLYQ/(CKQTCS*LLWD)
    LNS=LLMD*LLMHS*CKYS*CKCD/LLNXXS
    LNS = LNS/LLMHS         !来流音速无量纲则Ma/Re总是一起出现,故本程序中的雷诺数实为Re/Ma

    ! 4.重新初始化原始变量，初始化组分方程变量******************************
    if(SFXS==0) then
        YSBL(5,1:WGZSZD) = W_BD(5)
        do m = 1,ZFGS
            ZFBL(m,1:WGZSZD) = ZFBL_BD(m)
        enddo
    else
        open(1,file = './Input/XuSuan/CBTData',form = 'unformatted')    !写入文件
        read(1) ZDCZ_E
        read(1) (YSBL(:,m), m = 1,WGZS(WGTSZS))    !写入流场变量
        read(1) (ZFBL(:,m),m = 1,WGZS(WGTSZS))     !写入组分变量
        close(1)
    endif

    CZ_CBT(1:ZFGS,1:WGZSZD) = 0.D0
    GGBL_CBT(1:ZFGS,1:WGZSZD) = 0.D0

    ! 初始化源项中的Beta
    ChemJcb_Beta = 10.d0             !隐式推进使用(目前没有用)
    deallocate(Qf)
    
        ! 初始化Newton迭代求温度的相关变量(无量纲)
    ! 下面是经验值，需要调试
    ZGWD        = 100.D0 
    ZDWD        = 0.01D0 
    SLBZ_WDDD   = 1e-10
    
    
    end subroutine



    !读取Chemical Reaction 的输入文件
    subroutine ReadInfo_Chemical()
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer i,j,k,Mark    !定义变量

    open(1,file = './Input/NEF/InputChemical.dat')
    read(1,*)   !组分以及方程个数
    read(1,*) ZFGS
    read(1,*) FYFCGS
    
    allocate(ZFZL(ZFGS))
    allocate(MERZL(ZFGS),QTCS(ZFGS),LLZFZLFS(ZFGS),ARRXS(3,FYFCGS,2),HXDLXS(ZFGS,FYFCGS,2),SFSTPZ(FYFCGS),ZFPZXS(ZFGS,2))
    !用于计算粘性系数的量
    allocate(ZFLennard(ZFGS))
    allocate(ZFPZZJ(ZFGS))
    
    read(1,*)   ! 组分种类
    read(1,*) (ZFZL(i), i = 1,ZFGS)  
    read(1,*)   ! 组分摩尔质量
    read(1,*) (MERZL(i), i = 1,ZFGS)  
    read(1,*)   ! 组分质量分数 (将来需要修改SOS，这儿应该属于边界条件)
    read(1,*) (LLZFZLFS(i), i = 1,ZFGS)  
    read(1,*)   ! 组分碰撞系数 (将来需要修改SOS，这儿应该属于边界条件)
    do k = 1,2
        read(1,*) (ZFPZXS(i,k), i = 1,ZFGS)  
    enddo
    read(1,*)   !组分Lennard数，用于计算粘性系数
    read(1,*) (ZFLennard(i), i = 1,ZFGS)  
    read(1,*)   !组分碰撞直径，用于计算粘性系数
    read(1,*) (ZFPZZJ(i), i = 1,ZFGS) 
    read(1,*)   ! 化学反应当量系数
    do j = 1,FYFCGS
        read(1,*) HXDLXS(1:ZFGS,j,1),HXDLXS(1:ZFGS,j,2),SFSTPZ(j)
    end do
    read(1,*)   ! 阿累尼乌斯系数(正反应)
    do j = 1,FYFCGS
        read(1,*) (ARRXS(i,j,1), i =1,3)
    end do
    read(1,*)   ! 阿累尼乌斯系数(逆反应)
    do j = 1,FYFCGS
        read(1,*) (ARRXS(i,j,2), i =1,3)
    end do
    read(1,*) 
    read(1,*) Mark  ! 用于判断输入格式正确与否
    if(Mark/=201) then
        write(*,*) "Input Error in InputChemical.dat"
        stop
    endif

    close(1)

    ! 分配与组分相关的一些内存

    end subroutine 

    !读取热力学参数Input_Therm的输入文件
    subroutine ReadInfo_Therm()
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    integer i,j,k,Mark    !定义变量
    real*8 Tmp_T(6),T_aster,tmp,Poly_Coe(6)

    allocate(RLXXS(7,4,ZFGS),RLXWDFW(3,ZFGS))
    RLXXS(:,:,:) = 0.d0
    RLXWDFW(:,:) = 0.d0
    open(1,file = './Input/NEF/InputTherm.dat')
    read(1,*) 
    do j = 1,ZFGS
        read(1,*)
        read(1,"(3F10.3)") RLXWDFW(1:3,j)
        read(1,"(7E15.8)") RLXXS(1:7,1,j)
        read(1,"(7E15.8)") RLXXS(1:7,2,j)
    end do
    read(1,*) 
    read(1,*) Mark  ! 用于判断输入格式正确与否
    if(Mark/=201) then
        write(*,*) "Input Error in InputTherm.dat"
        stop
    endif

    close(1)

    ! 扩充热力学关系式中T的变化范围
    ! 防止T超出上界或低于下界
    do j = 1,ZFGS
        do i = 3,4
            T_aster = RLXWDFW(5-i,j) 
        
            ! 计算a1,设定a1使曲线连续（保证Cp连续）
            Poly_coe(1:6) = RLXXS(1:6,i-2,j)
            ! 构造T,T^2,T^3......
            Tmp_T(1) = 1.d0
            do k = 2,5
                tmp_T(k) = T_aster * tmp_T(k-1) 
            end do
            RLXXS(1,i,j) = Vecdot(tmp_T,Poly_Coe,5)
            
            ! 计算a6，使曲线的一阶导数连续（保证h连续）
            Tmp_T(1) = 1.d0
            tmp = 1.d0
            do k = 2,5
                tmp = tmp + 1.d0
                tmp_T(k) = T_aster * tmp_T(k-1) * (tmp-1.d0) / tmp
            end do
            tmp_T(6) =  1.d0 / T_aster
            RLXXS(6,i,j) = T_aster*( Vecdot(tmp_T,Poly_Coe,6) - RLXXS(1,i,j) )

        end do
    end do

    end subroutine 