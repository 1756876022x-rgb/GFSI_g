

    !申明变量
    !所有全局变量均大写
    MODULE MODULE_GFSI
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


    !气动力参数
    REAL*8, SAVE :: CKCD,CKMJ,SLXS,ZLXS,LJXS
    !CKCD参考长度,CKMJ参考面积,SLXS升力系数,ZLXS阻力系数,LJXS力矩系数
    REAL*8, SAVE :: LJZZB1(2:4),LJZZB2(2:4)   !LJZZB力矩轴坐标
    REAL*8, ALLOCATABLE, SAVE :: LTLXS(:,:),LTLJXS(:,:)
    !LTLXS流体力系数(三个方向),LTLJXS流体力矩系数


    !网格参数
    INTEGER, SAVE :: WGTSDQ,GYWG !WGTSDQ网格套数(当前),GYWG广义网格
    INTEGER, ALLOCATABLE, SAVE :: WGZS_BJ(:),JDZS_BJ(:),WGSYJDXH_BJ(:),WGSYJD_BJ(:)
    !WGZS_BJ(i)网格总数(边界i),JDZS_BJ(i)节点总数(边界i),WGSYJDXH_BJ网格所有节点序号(边界),WGSYJD_BJ网格所有节点(边界)
    INTEGER, ALLOCATABLE, SAVE :: JD_BJDYK(:),JD_BJDYJD(:),WG_BJDYWG(:) !JD_BJDYK网格(边界)对应块,JD_BJDYJD节点i(边界)对应节点

    INTEGER, ALLOCATABLE, SAVE :: JDZS(:),WGZS(:),MZS(:) !JDZS节点总数,WGZS网格总数,MZS面总数
    INTEGER, ALLOCATABLE, SAVE :: SFKY_WG(:),WGSYMXH(:),WGSYM(:),WGSYLJ(:)   !WGSYMXH网格所有面序号
    INTEGER, ALLOCATABLE, SAVE :: WGSYJDXH(:),WGSYJD(:)
    INTEGER, ALLOCATABLE, SAVE :: MLJWG(:,:),MSYJDXH(:),MSYJD(:) !MLJWG面连接网格，MSYJD面所有节点
    INTEGER, ALLOCATABLE, SAVE :: NIN(:),JDLJWGXH(:),JDLJWG(:),JDLJJDXH(:),JDLJJD(:) !JDLJWG节点连接网格,JDLJJD节点连接节点
    REAL*8, ALLOCATABLE, SAVE :: ZB_JD0(:,:),DWMZXJL(:)  !ZB_JD0坐标节点,DWMZXJL到物面最小距离


    !计算信息
    INTEGER, SAVE :: SFYCL,NXJSLX !来流条件
    !SFYCL是1/否0预处理,NXJSLX粘性计算类型
    REAL*8, SAVE :: LLMHS,LLYJ,LLCHJ,LNS,LLWD,BMWD !来流条件
    !LLMHS来流马赫数,LLYJ来流迎角,LLCHJ来流侧滑角,LNS雷诺数,LLWD来流温度(单位K,有量纲),BMWD壁面温度
    INTEGER, SAVE :: YFGSLX,YFPZCG,XZQLX,GXGDCG,MXCSJSFF,MXDSJSFF,GXTDPJFF,MJDCLFF,YXCFJZFF !空间参数
    !YFGSLX迎风格式类型,YFPZCG迎风偏置重构方法,XZQLX限制器类型,GXGDCG格心到格点的重构方法,MXCSJSFF面心参数计算方法,MXDSJSFF面心导数计算方法,GXTDPJFF格心梯度平均方法,MJDCLFF面间断处理方法,YXCFJZFF有限差分校正方法
    REAL*8, SAVE :: XZQCS_VENK !空间参数
    !XZQCS_VENK 限制器常数(Venkatakrishnan常数k)
    INTEGER, SAVE :: DDZS_NS,YSJZFLFF,SJTJFF,GSSMCS,ZDZSCFL_NS,ZDBLCFL_NS !时间参数
    !DDZS_NS迭代总数(NS,定常),YSJZFLFF隐式矩阵分裂方法,SJTJFF时间推进方法,GSSMCS高斯-赛德尔扫描次数,ZDZSCFL_NS	- NS方程自动CFL数的调节总数,1表示无调节,ZDBLCFL_NS- NS方程自动(CFL数调节)比率(即局部CFL数降为上一次的1/ZDBLCFL_NS),1表示无调节ZDZSCFL_NS自动变成1
    REAL*8, SAVE :: CFL_NS,SCYZ_GS,SCYZ_JACOB,CZGSXS,RUMIN,RUMAX,PMIN,PMAX,SLBZ_NS,SLBZ_NDD !时间参数
    !SCYZ_GS松弛因子(高斯-赛德尔),CZGSXS残值光顺系数,RUMIN,RUMAX密度的最大最小值,SLBZ_NS收敛标准(NS),SLBZ_NDD收敛精度(内迭代,GMRES和对称GS)

    INTEGER, SAVE :: ZLMX_TL,YFGSLX_TL,YFPZCG_TL,DDZS_TL !ZLMX_TL转捩模型
    REAL*8, SAVE :: TU0_TL,TLCLB_TL,CZGSXS_TL,CFL_TL,SLBZ_TL !TU0_TL湍流度,TLCLB_TL湍流/层流粘性之比
    INTEGER, SAVE :: NCUT,SFGYH  !NCUT截面数目
    REAL*8, SAVE :: MXZC !MXZC模型展长
    REAL*8, ALLOCATABLE, SAVE :: YCUT(:)
    INTEGER, SAVE :: JGBS_CZ,JGBS_QDL,JGBS_LC,JGBS_LCBC,SCWGZS
    !JGBS_CZ间隔步数(残值),JGBS_QDL间隔步数(气动力),JGBS_LC间隔步数(流场),JGBS_LCBC间隔步数(流场保存),SCWGZS输出网格总数

    INTEGER, SAVE :: SCWGFF
    !SCWGFF生成网格方法
    REAL*8, SAVE :: SFCHPJ,SFCHPJ2,MXSFYZ  !MXSFYZ模型缩放因子
    INTEGER, ALLOCATABLE, SAVE :: WGSX_BJ(:),WGSX_TI(:) !WGSX_BJ 边界网格属性,WGSX_TI 边界网格属性


    !流场参数
    REAL*8, ALLOCATABLE, SAVE :: YSBL(:,:),YSBL_JD(:,:)
    !YSBL原始变量(格心，ru,u,v,w,p)


    !非定常参数
    INTEGER, SAVE :: FDCDDZS,XSJDDZS_NS,DCDDCS,DDCSMZQ
    !SSJBS实时间步数,FDCDDZS非定常迭代总数,XSJDDZS_NS虚时间迭代总数(NS方程,非定常),DCDDCS定常迭代次数(实时间步的前几步为定常计算),DDCSMZQ迭代次数/每个周期
    REAL*8, SAVE :: PITCHMAX,PITCHFREQ,PITCHPHASE0,PLUNGMAX,PLUNGFREQ,PLUNGPHASE0,DTREAL,TOTAL_TIME


    !强迫运动
    INTEGER, SAVE :: SFJXQPYD,BJZS_QP
    !SFJXQPYD是1/否0进行强迫运动,BJZS_QP边界总数(需要进行强迫运动)
    INTEGER, ALLOCATABLE, SAVE :: BJFB_QP(:)
    !BJFB_QP边界分布(进行强迫运动的边界序号)


    !气动弹性,注意:这个程序的编写是默认进行气弹分析的边界必须在边界排列的前面,比如有3个物面,但只有前面两个有气弹问题
    REAL*8, SAVE :: LLMD,LLYS,LLDY,DTREAL_CSD,JQXS
    !LLMD来流密度,LLYS来流音速,LLDY来流动压
    INTEGER, SAVE :: ZXZS,ZXZS2,ZXZS3,SJJD_FSI
    !ZXZS模态总数,SJJD_FSI 时间精度
    CHARACTER*30, ALLOCATABLE, SAVE :: MODENAME(:),VALUENAME(:)
    !MODENAME模态名称,VALUENAME计算值的名称(用于存放计算结果)
    INTEGER, SAVE :: SFZXCZ,BJZS_FSI
    !SFZXCZ是1/否0振型插值,BJZS_FSI边界总数(需要进行气弹分析)
    INTEGER, ALLOCATABLE, SAVE :: BJFB_FSI(:)
    !iBJFB_CFD边界分布(进行气弹分析的边界序号)
    REAL*8, ALLOCATABLE, SAVE :: GYZL(:,:),GYGD(:,:),PLSL(:)
    !GYZL广义质量,GYGD广义刚度,PLSL频率矢量
    REAL*8, ALLOCATABLE, SAVE :: GYWY(:),AMATRIX(:,:),BMATRIX(:,:),GYHS(:,:),GYQDL(:,:)
    !GYWY广义位移,AMATRIX A矩阵,GYHS广义函数,GYQDL广义气动力
    INTEGER, SAVE :: JDZS_CSD
    !JDZS_CSD(用于描述模态)节点总数
    REAL*8, ALLOCATABLE, SAVE :: ZBJD_CSD(:,:),JGZX_CSD(:,:)
    !ZBJD_CSD节点坐标(NASTRAN振型节点对应的坐标),JGZX_CSD结构振型,表示Nastran计算出的三维振型x1,y1,z1,x1,y2,z2,....
    REAL*8, ALLOCATABLE, SAVE :: JGZX_CFD(:,:)
    !JGZX_CFD气动网格对应的振型(输出要的东西)


    !6DOF
    INTEGER, SAVE :: BJZS_SDOF,SJJD_SDOF
    !BJZS_SDOF边界总数(需要进行6自由度运动),SJJD_SDOF时间精度
    INTEGER, ALLOCATABLE, SAVE :: BJFB_SDOF(:),WGFB_SDOF(:),TSDZS6(:)
    !BJFB_SDOF边界分布(进行6自由度运动的边界序号),WGFB_SDOF网格分布(边界对应的体网格序号),TSDZS6刚体弹射点总数
    REAL*8, ALLOCATABLE, SAVE :: GTZL6(:),ZDGL6(:,:),ZXZB6(:,:),ZLFX6(:,:)
    !GTZL6刚体质量(Kg),ZDGL6刚体转动惯量(Ixx,Iyy,Izz)(Kg*m^2),ZXZB6刚体质心坐标(m),ZLFX6重力方向
    REAL*8, ALLOCATABLE, SAVE :: TSDZB6(:,:,:),TSL6(:,:,:),TSLJ6(:,:,:),TSJL6(:,:,:)
    !TSDZB6刚体弹射点坐标(相对质心坐标)(m),TSL6刚体弹射力和距离(N),TSLJ6刚体弹射力力矩(N*m),TSJL6刚体弹射距离(m)
    REAL*8, ALLOCATABLE, SAVE :: GYWY6(:,:),GYHS6(:,:,:),GYQDL6(:,:,:),GYQDL6_CZ(:),GYWL6(:)
    !GYWY6广义位移(x,phi,v,omega),GYHS6广义函数,GYQDL6广义气动力,GYQDL6_CZ广义气动力(插值),GYWL6广义外力
    REAL*8, SAVE :: DTREAL_SDOF,BHJZ1_SDOF(2:4,2:4),BHJZ2_SDOF(2:4,2:4)  !BHJZ1_SDOF变换矩阵(从惯性系到非惯性系)

    !Defined by Liao
    REAL*8, ALLOCATABLE, SAVE :: ZB_JD000(:,:)
    REAL*8, SAVE :: DTREAL_UNSTD
    INTEGER, SAVE :: BCSSJB
    CHARACTER*30, ALLOCATABLE, SAVE :: SDOFNAME(:)

    !高超音速精度渐增和马赫数渐增  Defined by Liao
    INTEGER, SAVE :: MHSJZ !高超声速启用马赫数渐增 0不启用  1启用
    REAL*8,  SAVE :: MHSCC !初始马赫数
    INTEGER, SAVE :: CSBS !初算步数
    INTEGER, SAVE :: GDBS !过渡至LLMHS的步数
    INTEGER, SAVE :: JDJZ   !精度渐增 0不启用  1启用
    INTEGER, SAVE :: JDCSBS !精度渐增初算步数
    INTEGER, SAVE :: JDGDBS !精度渐增至二阶过渡步数
    INTEGER, SAVE :: BJWD   !边界采用稳定格式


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
    end MODULE MODULE_GFSI
