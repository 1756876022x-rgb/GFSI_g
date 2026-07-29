    Module Module_CBT

    implicit none

    ! 轴对称特殊处理
    INTEGER,SAVE :: SFZDC                          ! 是否考虑轴对称
    INTEGER,SAVE :: SFFL                           ! 是否使用解耦算法


    ! 化学反应
    ! 单位 CKWD [K] CKMD [Kg/m3] !!!
    INTEGER,SAVE :: SFHXFY                          ! 是否考虑化学反应
    INTEGER,SAVE :: ZFGS                            ! 组分种类
    INTEGER,SAVE :: FYFCGS                          ! 反应方程个数
    REAL*8, PARAMETER :: PSQTCS=8314                ! 普适气体常数 Kj/(mol*K)

    integer,allocatable, save :: ZFZL(:)            !组分种类，区分是原子分子（非0）还是带电离子（0）
    REAL*8, ALLOCATABLE, SAVE :: ZFPZXS(:,:)        ! 组分的碰撞系数 (组分编号, 第三体类型) 0:无,1:M1,2:M2
    REAL*8, ALLOCATABLE, SAVE :: MERZL(:)           ! 组分摩尔质量 不带量纲
    REAL*8, ALLOCATABLE, SAVE :: QTCS(:)            ! 组分气体常数 不带量纲
    REAL*8, ALLOCATABLE, SAVE :: RLXXS(:,:,:)       ! 热力学系数(Tm,Tu),(Tl,Tm),(Tu,Tpinf),(Tlinf,Tl)
    REAL*8, ALLOCATABLE, SAVE :: RLXWDFW(:,:)       ! 热力学系数的温度变化范围 (Tl,Tu,Tm)
    REAL*8, ALLOCATABLE, SAVE :: ARRXS(:,:,:)       ! Arrhenius公式系数(3,FYFCGS,2)
    REAL*8, ALLOCATABLE, SAVE :: HXDLXS(:,:,:)      ! 化学当量系数(组分，方程，正逆)
    REAL*8, ALLOCATABLE, SAVE :: SFSTPZ(:)             ! 反应是否有三体碰撞

    REAL*8, ALLOCATABLE, SAVE :: ZFBL(:,:)          ! 组分变量(rou1,rou2,rou3,rou4,....)
    REAL*8, ALLOCATABLE, SAVE :: ZFBL_JD(:,:)          ! 节点组分变量(rou1,rou2,rou3,rou4,....)
    REAL*8, ALLOCATABLE, SAVE :: ZFBL0(:,:)
    REAL*8, ALLOCATABLE, SAVE :: CZ_CBT(:,:)
    REAL*8, ALLOCATABLE, SAVE :: STIDU(:,:,:)      ! 组分梯度
    REAL*8, ALLOCATABLE, SAVE :: ZLFSTIDU(:,:,:)      ! 质量分数梯度
    REAL*8, ALLOCATABLE, SAVE :: YXYKBJZ(:,:)       ! 源项雅可比矩阵
    REAL*8, ALLOCATABLE, SAVE :: GGBL_CBT(:,:)
    REAL*8, ALLOCATABLE, SAVE :: XZQ_CBT(:,:)

    REAL*8, SAVE :: TZGamma                         ! 远场来流Gamma
    REAL*8, SAVE :: CKQTCS                          ! 参考气体常数(以远场来流定义)
    REAL*8, SAVE :: CKWD                            ! 参考温度(以远场来流定义)
    REAL*8, SAVE :: CKMD                            ! 参考密度
    REAL*8, SAVE :: CKYS                            ! 参考音速
    REAL*8, SAVE :: CKMERZL                         ! 参考摩尔质量

    REAL*8, SAVE :: LLNXXS                           !来流粘性系数(用于无量纲化)
    REAL*8, ALLOCATABLE, SAVE :: LLZFZLFS(:)        ! 边界处的来流组分质量分数
    REAL*8, SAVE ::              LLYQ               ! 边界处的来流压强（边界条件输入，单位K）

    !用于计算粘性系数的参数
    REAL*8, ALLOCATABLE, SAVE :: ZFLennard(:)        ! 组分Lennard数
    REAL*8, ALLOCATABLE, SAVE :: ZFPZZJ(:)        ! 组分碰撞直径


    REAL*8, SAVE :: W_BD(5)                         ! 边界处的原始变量(无量纲)
    REAL*8, ALLOCATABLE, SAVE :: ZFBL_BD(:)         ! 边界处的组分密度(无量纲)

    REAL*8, SAVE :: ChemJcb_Beta                    ! 源项雅可比矩阵中的Beta

    REAL*8, ALLOCATABLE, SAVE :: ZDCZ_ZF(:),PJCZ_ZF1(:),PJCZ_ZF2(:) ! 统计残差用
    REAL*8, SAVE ::              ZDCZ_SYZF

    ! 解耦计算中化学反应收敛标准
    REAL*8, SAVE ::               eps_chem
    REAL*8, SAVE ::               Min_Chem
    REAL*8, SAVE ::               dT_max
    REAL*8, SAVE ::               dT_ratio
    REAL*8, parameter ::          Newton_iteration_standard=1e-6         !牛顿迭代收敛标准

    ! Newton迭代求温度的相关设计值
    REAL*8, SAVE ::         ZGWD        !最高温度
    REAL*8, SAVE ::         ZDWD        !最低温度
    REAL*8, SAVE ::         SLBZ_WDDD   !温度迭代收敛标准

    end 

    !    ! 矢量点积    
    !说明：原GFSI中的矢量点积仅限与维数为3的数组，此处可以运算任意维
    Module Module_Cmp

    contains

    function Vecdot(v1,v2,n)
    implicit none
    real*8 v1(n),v2(n),Vecdot
    integer i,n

    Vecdot = 0.d0
    do i = 1,n
        Vecdot = Vecdot + v1(i)*v2(i)
    end do
    end function
    end module


