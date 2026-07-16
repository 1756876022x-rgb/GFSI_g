    !2015/3/27
    !赵承熙添加：使用最小二乘原理计算格心处的梯度QDeriv,TDeriv
    !两大扩展方向：使用更多的网格，给权重
    
    subroutine Gradient_Least_Square(m,QDeriv,TDeriv)
    use MODULE_CFD
    implicit none
    integer,parameter::Nneighbour=30    !模板点的上限
    integer, intent (in) :: m   !定义变量
    integer n1,n2,n(Nneighbour,2)    !网格邻居,最后的数组用于保存邻居网格的编号，第一列是网格编号，第二列是相应面的编号
    integer nf         !网格面
    integer count_neighbour       !用于邻居的计数
    real*8 gxzb(2:4),Qgx(5),QDeriv(2:4,5),TDeriv(2:4)   !QDeriv(:,i)表示变量i的空间导数
    integer j,kj,kj2,i
    real*8,allocatable :: distance(:,:)   !距离矩阵
    real*8,allocatable :: delta_W(:,:)  !原始变量差值
    real*8 Tm , T_neighbour

    QDeriv(:,:) = 0.d0; TDeriv(:) = 0.d0    !赋初值
    
    !第一步：寻找网格的邻居网格，并记录它们的编号********************************
    i=0
    n(1:Nneighbour,1:2)=0.d0
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        
        !第一种普通方法：通过面来寻找邻居网格点，但是这样点数比较少
        !当前网格面
        nf = WGSYM(j)
        n(i,2) = nf
        !寻找网格邻居
        n1 = MLJWG(1,nf); n2 = MLJWG(2,nf)
        !已经找到一个邻居
        i=i+1
        if (n1==m)then
            n(i,1) = n2
        else
            n(i,1) = n1
        endif
        !计算格心间的距离
        
    enddo
    !记录网格邻居总数
    count_neighbour=i
    
    !第二步：距离和原始变量差分赋值********************************************
    allocate(distance(count_neighbour,3))      !三方向的差值
    allocate(delta_W(count_neighbour,6))       !五个原始变量加上温度
    distance(1:count_neighbour,1:3)=0.d0
    delta_W(1:count_neighbour,1:5)=0.d0
    do i=1,count_neighbour
        
        !如是边界，应该采用虚网格技术
        if(n(i,1)<0) then
            call GhostCell(n(i,2),gxzb,Qgx)    !计算虚网格格心坐标gxzb和流场参数Qgx
            distance(i,1:3) = ZB_GX(2:4,m)-gxzb(2:4)
            delta_W(i,1:5) = YSBL(1:5,m)-Qgx(1:5)
            !计算温度
            Tm = GAMMA_NS * YSBL(5,m) / YSBL(1,m)
            T_neighbour = GAMMA_NS * Qgx(5) / Qgx(1)
            delta_W(i,6) = Tm - T_neighbour
        else
            
        endif
    enddo
    
    
    end subroutine  Gradient_Least_Square