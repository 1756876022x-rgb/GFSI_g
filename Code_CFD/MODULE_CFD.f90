

    !申明全局的动态变量
    !所有全局变量均大写
    MODULE MODULE_CFD
    use Module_Basic
    implicit none

    !基本变量
    INTEGER, SAVE ::  BJZS,BJZS_WM,JDZS_BJZS,WGZS_BJZS,WGSYJDXH_BJZS
    !BJZS边界总数,BJZS_WM边界总数(物面),JDZS_BJZS节点总数(边界),WGZS_BJZS网格总数(边界),WGSYJDXH_BJZS网格所有节点序号总数(边界)

    INTEGER, SAVE ::  WGTSZS,JDZSMT,WGZSMT,MZSMT
    !WGTSZS网格套数(总数),JDZSMT节点总数最大(每套),WGZSMT网格总数最大(每套),MZSMT面总数最大(每套)

    INTEGER, SAVE ::  WGSYJDXHMT,WGSYMXHMT,MSYJDXHMT
    !WGSYJDXHMT网格所有节点序号最大(每套),WGSYMXHMT网格所有面序号最大(每套),MSYJDXHMT面所有节点序号最大(每套)

    INTEGER, SAVE ::  JDZSZD,WGZSZD,MZSZD
    !JDZSZD节点总数最大(所有),WGZSZD网格总数最大(所有),MZSZD面总数最大(所有)

    INTEGER, SAVE ::  WGSYJDXHZD,WGSYMXHZD,MSYJDXHZD
    !WGSYJDXHZD网格所有节点序号最大(所有),WGSYMXHZD网格所有面序号最大(所有),MSYJDXHZD面所有节点序号最大(所有)

    !定义公共变量
    !气动力参数
    REAL*8, SAVE :: CKCD,CKMJ,SLXS,ZLXS,LJXS,ZLXS_P,ZLXS_F
    !CKCD参考长度,CKMJ参考面积,SLXS升力系数,ZLXS阻力系数,LJXS力矩系数

    REAL*8, SAVE :: LJZZB1(2:4),LJZZB2(2:4)   !LJZZB力矩轴坐标

    REAL*8, ALLOCATABLE, SAVE :: LTLXS_P(:,:),LTLJXS_P(:,:),LTLXS_F(:,:),LTLJXS_F(:,:)
    !LTLXS_P流体力系数(压力,三个方向),LTLJXS_P流体力矩系数

    !网格参数
    INTEGER, SAVE :: WGTSDQ
    !WGTSDQ网格套数(当前)

    INTEGER, ALLOCATABLE, SAVE :: WGZS_BJ(:),JDZS_BJ(:),WGSYJDXH_BJ(:),WGSYJD_BJ(:)
    !WGZS_BJ(i)网格总数(边界i),JDZS_BJ(i)节点总数(边界i),WGSYJDXH_BJ网格所有节点序号(边界),WGSYJD_BJ网格所有节点(边界)

    INTEGER, ALLOCATABLE, SAVE :: JD_BJDYJD(:),WG_BJDYWG(:) !JD_BJDYJD节点i(边界)对应节点

    INTEGER, ALLOCATABLE, SAVE :: JDZS(:),WGZS(:),MZS(:) !JDZS节点总数,WGZS网格总数,MZS面总数
    INTEGER, ALLOCATABLE, SAVE :: SFKY_WG(:),SFKY_M(:)   !SFKY_WG是0否1可用(网格)
    INTEGER, ALLOCATABLE, SAVE :: WGSYJDXH(:),WGSYJD(:),JDLJJDXH(:),JDLJJD(:)
    INTEGER, ALLOCATABLE, SAVE :: WGSYMXH(:),WGSYM(:),WGSYLJ(:)   !WGSYMXH网格所有面序号,WGSYLJ网格所有邻居
    INTEGER, ALLOCATABLE, SAVE :: MLJWG(:,:),MSYJDXH(:),MSYJD(:) !MLJWG面连接网格，MSYJD面所有节点
    INTEGER, ALLOCATABLE, SAVE :: JDLJWGXH(:),JDLJWG(:) !JDLJWG节点连接网格
    REAL*8, ALLOCATABLE, SAVE :: ZB_JD(:,:),ZB_GX(:,:)  !ZB_JD坐标节点,ZB_GX坐标格心
    REAL*8, ALLOCATABLE, SAVE :: FXSL_MX(:,:),WGTJ(:),DWMZXJL(:),DELTMAX(:)
    !FXSL_MX法向矢量(面心),WGTJ网格体积,DWMZXJL到物面最小距离,DELTMAX为网格的dx、dy、dz的最大值(DES时使用)

    REAL*8, ALLOCATABLE, SAVE :: ZB_MX(:,:)
    !ZB_MX坐标(面心)

    REAL*8, ALLOCATABLE, SAVE :: QZXS_JD(:)
    !QZXS_JD权值系数(节点),采用加权方法计算节点值

    INTEGER, ALLOCATABLE, SAVE ::WGZS0(:)        !JDSX节点属性

    !网格结构化
    INTEGER, SAVE :: YFPZCG_Stru    !YFPZCG_Stru迎风偏置重构方法(结构网格)
    INTEGER, ALLOCATABLE, SAVE :: MLJWG2(:,:),MLJWG3(:,:)


    !NS方程的参数
    INTEGER, SAVE :: SFYCL,NXJSLX,NXJSLX0 !来流条件
    !SFYCL是1/否0预处理,NXJSLX粘性计算类型

    REAL*8, SAVE :: LLMHS,LLMHS0,LLYJ,LLCHJ,LNS,LLWD,BMWD !来流条件
    !LLMHS来流马赫数,LLYJ来流迎角,LNS雷诺数,LLWD来流温度(单位K,有量纲),BMWD壁面温度

    INTEGER, SAVE :: YFGSLX,YFGSLX0,YFPZCG,YFPZCG0,XZQLX,MXDSJSFF,MXDSJSFF0,GXTDPJFF,MJDCLFF,YXCFJZFF !空间参数
    !YFGSLX迎风格式类型,YFPZCG迎风偏置重构方法,XZQLX限制器类型,MXDSJSFF面心导数计算方法
    !GXTDPJFF格心梯度平均方法,MJDCLFF面间断处理方法,YXCFJZFF有限差分校正方法

    REAL*8, SAVE :: YFPZCGJD,YFPZCGJD0,XZQCS_VENK !空间参数
    !YFPZCGJD迎风偏置重构方法的精度,XZQCS_VENK 限制器常数(Venkatakrishnan常数K)

    INTEGER, SAVE :: DDZS_NS,SJTJFF,GSSMCS !时间参数
    !DDZS_NS迭代总数(NS,定常),SJTJFF时间推进方法,GSSMCS高斯-赛德尔扫描次数

    REAL*8, SAVE :: CFL_NS,SCYZ_GS,SCYZ_JACOB,RUMIN,RUMAX,PMIN,PMAX,SLBZ_NS !时间参数
    !SCYZ_GS松弛因子(高斯-赛德尔),RUMIN,RUMAX密度的最大最小值,SLBZ_NS收敛标准(NS),SLBZ_NDD收敛精度(内迭代,GMRES和对称GS)

    REAL*8, SAVE :: GAMMA_NS,CLPRANDTL,TLPRANDTL
    !GAMMA_NS比热比,CLPRANDTL层流Prandtl数,TLPRANDTL湍流Prandtl数

    REAL*8, ALLOCATABLE, SAVE :: YSBL(:,:),YSBL_JD(:,:)
    !YSBL原始变量(格心，ru,u,v,w,p)

    REAL*8, ALLOCATABLE, SAVE :: CZ_NS(:,:),GGBL(:,:)
    !CZ_NS残值,GGBL公共变量

    REAL*8, ALLOCATABLE, SAVE :: ZDTZZH_MX(:),DDSJBC(:)
    !ZDTZZH_MX最大特征值(面心),DDSJBC当地时间步长

    REAL*8, ALLOCATABLE, SAVE :: QTIDU(:,:,:)
    !QTIDU格心处梯度

    REAL*8, ALLOCATABLE, SAVE :: XZQ(:,:),TTIDU(:,:)
    !XZQ限制器

    REAL*8, ALLOCATABLE, SAVE :: CZ_NS0(:,:),SHBL0(:,:)
    REAL*8, ALLOCATABLE, SAVE :: AJACOB(:,:,:)      !Jacob矩阵
    REAL*8, ALLOCATABLE, SAVE :: VSPAC(:,:,:) !VSPAC矢量空间
    REAL*8, ALLOCATABLE, SAVE :: YSBL_ML(:,:),YSBL_MR(:,:)

    !湍流模型的参数
    INTEGER, SAVE :: ZLMX_TL !ZLMX_TL转捩模型
    REAL*8, SAVE :: TU0_TL,TLCLB_TL,CFL_TL !TU0_TL湍流度,TLCLB_TL湍流/层流粘性之比
    REAL*8, ALLOCATABLE, SAVE :: TLNX(:),TLNX_JD(:),WQD(:),YBLM(:)  !TLNX湍流粘性,WQD涡强度,YBLM应变率的模


    !SA模型的参数
    REAL*8, SAVE :: CT3_SA,CT4_SA,CB1_SA,CB2_SA,SIGMASA,CV1_SA,KAPPA_SA,CW2_SA,CW3_SA,VCFLOW
    REAL*8, ALLOCATABLE, SAVE :: VC(:),VC_JD(:)
    REAL*8, SAVE :: ZDCZ_SA,PJCZ_SA,PJCZ_SA2


    !KW模型的参数
    REAL*8, SAVE :: SIGMAK1,SIGMAK2,SIGMAW1,SIGMAW2,BETA1_KW,BETA2_KW,CMU_KW
    REAL*8, SAVE :: A1_KW,BETAS_KW,KAPPA_KW,ALPHA1_KW,ALPHA2_KW,KWFLOW(2)
    REAL*8, ALLOCATABLE, SAVE :: KWT(:,:),KWT_JD(:,:)
    REAL*8, SAVE :: ZDCZ_K,PJCZ_K,PJCZ_K2,ZDCZ_W,PJCZ_W,PJCZ_W2


    !gamma-ReTheta转捩模型的参数
    REAL*8, SAVE :: C_THETAT,SIGMA_THETAT,C_E1,C_A1,C_E2,C_A2,SIGMA_F
    REAL*8, ALLOCATABLE, SAVE :: GAMMAT(:),RETHETA2(:)  !GAMMAT为转捩模型Gamma, RETHETA2为RETHETA波浪
    REAL*8, SAVE :: ZDCZ_RE,PJCZ_RE,PJCZ_RE2,ZDCZ_GAMA,PJCZ_GAMA,PJCZ_GAMA2


    !非定常流场参数
    INTEGER, SAVE :: XSJBS,FDCDDZS,XSJDDZS_NS,DCDDCS
    !XSJBS虚时间步数,SSJBS实时间步数,FDCDDZS非定常迭代总数,XSJDDZS_NS虚时间迭代总数(NS方程,非定常),DCDDCS定常迭代次数(实时间步的前几步为定常计算)

    REAL*8, SAVE :: DTREAL,TOTAL_TIME     !DTREAL实时间步长,TOTAL_TIME总时间
    REAL*8, ALLOCATABLE, SAVE :: ZB_JD1(:,:),YSBL1(:,:),VC1(:),KWT1(:,:),GAMMAT1(:),RETHETA21(:),WGTJ1(:),VGRDNOD(:,:)
    REAL*8, ALLOCATABLE, SAVE :: ZB_JD2(:,:),YSBL2(:,:),VC2(:),KWT2(:,:),GAMMAT2(:),RETHETA22(:),WGTJ2(:)


    !后处理参数
    INTEGER, SAVE :: NCUT,SFGYH  !NCUT截面数目

    INTEGER, ALLOCATABLE, SAVE :: MFCUT(:),NGCUT(:),NNPCUT(:),NPVCUT(:,:),NODCUTTONOD(:,:) 
    !MFCUT(i)(第(i)段截面)线化是否成功,NGCUT(n)截面n上的网格数目,NPVCUT(2,i)网格i连接的节点,NODCUTTONOD(2,i)节点i所在网格边两端的节点编号

    REAL*8, SAVE :: MXZC !MXZC模型展长
    REAL*8, ALLOCATABLE, SAVE :: YCUT(:),XMAXMINCUT(:,:) !XMAXMINCUT截面的最大(1)最小(2)x坐标值

    INTEGER, SAVE :: JGBS_CZ,JGBS_QDL,JGBS_LC,JGBS_LCBC,SCWGZS
    !JGBS_CZ间隔步数(残值),JGBS_QDL间隔步数(气动力),JGBS_LC间隔步数(流场),JGBS_LCBC间隔步数(流场保存),SCWGZS输出网格总数

    REAL*8, SAVE :: ZDCZ_E,ZDCZ_RU,PJCZ_RU1,PJCZ_RU2,PJCZ_E1,PJCZ_E2,CLOCK_START
    !ZDCZ_E最大残值(e),PJCZ_RU1平均残值(密度Rou)的1范数

    INTEGER, SAVE :: iMax_Ru,iMin_Ru,iMax_P,iMin_P,iLimit_RuP,iLimit_CFL,iLimit_CFL_Percent
    !限制次数

    !Defined by Liao
    REAL*8,  SAVE :: UVW_inf(3) !来流三个方向无量纲速度
    INTEGER, SAVE :: MHSJZ !高超声速启用马赫数渐增 0不启用  1启用
    REAL*8,  SAVE :: MHSCC !初始马赫数
    INTEGER, SAVE :: CSBS !初算步数
    INTEGER, SAVE :: GDBS !过渡至LLMHS的步数
    INTEGER, SAVE :: JDJZ   !精度渐增 0不启用  1启用
    INTEGER, SAVE :: JDCSBS !精度渐增初算步数
    INTEGER, SAVE :: JDGDBS !精度渐增至二阶过渡步数
    INTEGER, SAVE :: BJWD   !边界采用稳定格式



    !Defined by ZCX
    REAL*8, SAVE :: CLXS  !侧力系数


    !++++++++++++++++++++++++++++++++++++++++++++++
    !自定义操作符
    interface operator (.ysqh.)  !矢量元素求和
    module procedure EleSum
    end interface

    interface operator (.yspfh.) !矢量元素平方和
    module procedure EleSquarSum
    end interface

    interface operator (.slqm.) !矢量求模
    module procedure Elenorm
    end interface

    interface operator (.sldj.)  !矢量点积
    module procedure DotProduct
    end interface


    contains
    function EleSum(A)  !矢量元素求和
    real*8, intent (in) :: A(3)
    real*8 EleSum
    integer i

    EleSum = 0.
    do i = 1,3    !循环元素
        EleSum = EleSum+A(i)
    enddo
    end function EleSum

    function EleSquarSum(A) !矢量元素平方和
    real*8, intent (in) :: A(3)
    real*8 EleSquarSum
    integer i

    EleSquarSum = 0.
    do i = 1,3    !循环元素
        EleSquarSum = EleSquarSum+A(i)*A(i)
    enddo
    end function EleSquarSum

    function Elenorm(A) !矢量求模
    real*8, intent (in) :: A(3)
    real*8 Elenorm
    integer i

    Elenorm = 0.
    do i = 1,3    !循环元素
        Elenorm = Elenorm+A(i)*A(i)
    enddo
    Elenorm = dsqrt(Elenorm)
    end function Elenorm

    function DotProduct(A,B)  !矢量点积
    real*8, intent (in) :: A(3),B(3)
    real*8 DotProduct
    integer i

    DotProduct = 0.
    do i = 1,3    !循环元素
        DotProduct = DotProduct+A(i)*B(i)
    enddo
    end function DotProduct
    END MODULE MODULE_CFD

