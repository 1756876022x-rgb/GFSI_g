

    !定义全局变量
    !所有全局变量均大写
    MODULE MODULE_GRID
    use Module_Basic
    implicit none

    INTEGER, SAVE ::  BJZS2,BJZS_WM2,JDZS_BJ2,WGZS_BJ2,WGSYJDXH_BJ2	!BJZS2边界总数(最大),BJZS_WM2边界总数(物面)(最大),JDZS_BJ2节点总数(边界)(最大),WGZS_BJ2网格总数(边界)(最大),WGSYJDXH_BJ2网格所有节点序号总数(边界)(最大)
    INTEGER, SAVE ::  WGTSZS2,JDZS2,WGZS2,MZS2	    !WGTSZS2网格套数总数(最大),JDZS2节点总数(最大),WGZS2网格总数(最大),MZS2面总数(最大)
    INTEGER, SAVE ::  WGSYJDXH2,WGSYMXH2,JDLJJDXH2,MSYJDXH2	!WGSYJDXH2网格所有节点序号(最大),WGSYMXH2网格所有面序号(最大),MSYJDXH2面所有节点序号(最大)

    INTEGER, SAVE :: WGCPX,SCWGFF,ZBX
    !WGLX(输入)网格的类型,SCWGFF生成网格方法,ZBX网格坐标系
    REAL*8, SAVE :: SFCHPJ,SFCHPJ2,MXSFYZ  !MXSFYZ模型缩放因子
    INTEGER, SAVE :: BJZS,BJZS_WM,BJZS_DCM1,BJZS_DCM2                !BJZS边界总数,BJZS_WM边界总数(物面),BJZS_DCM边界总数(对称面)
    INTEGER, ALLOCATABLE, SAVE :: JDZS_BJ(:),WGZS_BJ(:)    !JDZS_BJ节点总数(边界),WGZS_BJ网格总数(边界)
    INTEGER, ALLOCATABLE, SAVE :: WGSYJDXH_BJ(:),WGSYJD_BJ(:),WGSYLJ_BJ(:),WG_BJDYWG(:),JD_BJDYJD(:)
    !WGSYJDXH_BJ网格所有节点序号(边界),WGSYJD_BJ网格所有节点(边界),WGSYLJ_BJ网格所有邻居(边界),WG_BJDYWG网格(边界)对应网格(全局)
    REAL*8, ALLOCATABLE, SAVE :: ZBJD_BJ(:,:)

    !对全局变量,则后缀省略
    INTEGER, SAVE :: WGTSZS    !WGTSZS网格套数总数
    INTEGER, ALLOCATABLE, SAVE :: JDZS(:),WGZS(:) !JDZS节点总数,WGZS网格总数
    INTEGER, ALLOCATABLE, SAVE :: WGSYMXH(:),WGSYM(:),WGSYLJ(:),WGSYJDXH(:),WGSYJD(:)
    INTEGER, SAVE :: MJDZS,MJDZS0    !面节点
    INTEGER, SAVE :: MJD(4),MJD0(4)    !面节点
    INTEGER, ALLOCATABLE, SAVE :: NIN(:),JDLJWGXH(:),JDLJWG(:),JDLJJDXH(:),JDLJJD(:) !JDLJWG节点连接网格,JDLJJD节点连接节点
    INTEGER, ALLOCATABLE, SAVE :: JDSX(:)    !JDSX节点属性
    INTEGER, ALLOCATABLE, SAVE :: MZS(:),MLJWG(:,:),MSYJDXH(:),MSYJD(:),MSYB(:) !MSYB面所有边
    REAL*8, ALLOCATABLE, SAVE :: ZB_JD(:,:)       !ZB_JD节点坐标
    INTEGER, ALLOCATABLE, SAVE :: WGSX_BJ(:),WGSX_TI(:) !WGSX_BJ 边界网格属性,WGSX_TI 边界网格属性
    INTEGER, ALLOCATABLE, SAVE :: SFKY_WG(:),SFKY_M(:)   !SFKY_WG是0否1可用(网格)
    REAL*8, ALLOCATABLE, SAVE :: DWMZXJL(:),WGTJ(:)   !DWMZXJL到物面最小距离,WGTJ网格体积

    REAL*8, ALLOCATABLE, SAVE :: ZB_JD0(:,:)       !ZB_JD0初始节点坐标


    !网格
    INTEGER, SAVE :: ZMWGZS      !ZMWGZS阵面网格总数
    INTEGER, ALLOCATABLE, SAVE :: ZMWG(:),ZXJLDYWG(:)      !ZMWG阵面网格,ZXJLDYWG最小距离对应的物面网格编号
    INTEGER, ALLOCATABLE, SAVE :: BJZS_QT(:)                    !BJZS_QT边界总数(嵌套,用于记录每套网格参与嵌套的边界的数目)



    !公共变量
    REAL*8, SAVE :: VECTOR1(2:4),VECTOR2(2:4)
    INTEGER, SAVE :: GRDNOD(100),GRDNODSUM


    !*********************************************************************************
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
    real*8 EleSum
    real*8, intent (in):: A(3) !定义变量
    integer i
    EleSum = 0.
    do i = 1,3
        EleSum = EleSum+A(i)
    enddo
    end function EleSum

    function EleSquarSum(A) !矢量元素平方和
    real*8 EleSquarSum
    real*8, intent (in):: A(3) !定义变量
    integer i
    EleSquarSum = 0.
    do i = 1,3
        EleSquarSum = EleSquarSum+A(i)*A(i)
    enddo
    end function EleSquarSum

    function Elenorm(A) !矢量求模
    real*8 Elenorm
    real*8, intent (in):: A(3) !定义变量
    integer i
    Elenorm = 0.
    do i = 1,3
        Elenorm = Elenorm+A(i)*A(i)
    enddo
    Elenorm = dsqrt(Elenorm)    !开根号
    end function Elenorm

    function DotProduct(A,B)  !矢量点积
    real*8 DotProduct
    real*8, intent (in):: A(3),B(3) !定义变量
    integer i
    DotProduct = 0.
    do i = 1,3
        DotProduct = DotProduct+A(i)*B(i)
    enddo
    end function DotProduct
    END MODULE MODULE_GRID
