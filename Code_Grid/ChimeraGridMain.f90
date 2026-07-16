

!重叠网格主程序
subroutine ChimeraGridMain()
    use MODULE_GRID
    implicit none
    integer i,j,k,m,nf,kkk,m2,jd,n1,n2   !定义变量
    real*8 vctr(2:4),gx_m(2:4),gx_m2(2:4)

    nf = 0

    write(*,*) '   To Compute the Chimera Grid.'

    !记录每套网格参与嵌套的边界的数目
    allocate(BJZS_QT(0:WGTSZS)); BJZS_QT(:) = 0   !分配空间并赋值
    do k = 1,WGTSZS
        BJZS_QT(k) = BJZS_QT(k-1)
        do while(BJZS_QT(k) < 100)   !循环
            BJZS_QT(k) = BJZS_QT(k)+1; i = nf   !中间变量
            do m = WGZS(k-1)+1,WGZS(k)
                do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                    if(WGSYLJ(j) == -BJZS_QT(k)) nf = nf+1   !改变值
	            enddo
	        enddo
	        if(nf == i) exit   !搜索完毕
        enddo
        BJZS_QT(k) = BJZS_QT(k)-1
    enddo


    !计算节点连接的网格
    JDLJWGXH(:) = 0
    do m = 1,WGZS(WGTSZS)
	    do j = WGSYJDXH(m-1)+1,WGSYJDXH(m)   !循环每个网格节点
	        JDLJWGXH(WGSYJD(j)) = JDLJWGXH(WGSYJD(j))+1
	    enddo
    enddo

    do i = 1,JDZS(WGTSZS)   !循环每个节点
	    JDLJWGXH(i) = JDLJWGXH(i)+JDLJWGXH(i-1)
    enddo

    NIN(:) = 0; JDLJWG(:) = 0
    do m = 1,WGZS(WGTSZS)
	    do j = WGSYJDXH(m-1)+1,WGSYJDXH(m)   !循环每个网格节点
	        i = WGSYJD(j)
	        NIN(i) = NIN(i)+1
	        JDLJWG(JDLJWGXH(i-1)+NIN(i)) = m   !正式记录
	    enddo
    enddo


    !标记网格属性
    SFKY_WG(:) = 0; SFKY_M(:) = 0 !变量借用,用于记录网格的贡献单元, 如果为-1表示物体内部的网格,是严禁作为边界的
    !先标记内部边界
    NIN(:) = 0
    do m = 1,WGZS(WGTSZS)
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)   !循环每个网格面
            if((WGSYLJ(j) < -100000) .and. ((WGSYLJ(j) > -110000))) exit      !内部边界
        enddo
        if(j <= WGSYMXH(m)) NIN(WGSYJD(WGSYJDXH(m-1)+1 : WGSYJDXH(m))) = 1
    enddo
    !标记边界网格:边界点连接的网格且SFKY_WG(m) /= -100001
    do i = 1,JDZS(WGTSZS)
        if(NIN(i) == 0) cycle
	    do j = JDLJWGXH(i-1)+1,JDLJWGXH(i)
	        m = JDLJWG(j); SFKY_WG(m) = -100001 !标记
	    enddo
    enddo
    !对边界进一步处理,以便与流场计算一致,此处重叠两层
    do kkk = 1,3
        NIN(:) = 0
        do m = 1,WGZS(WGTSZS)
            if(SFKY_WG(m) /= -100001) cycle
	        do j = WGSYMXH(m-1)+1,WGSYMXH(m)   !循环每个网格面
                nf = WGSYM(j)
	            NIN(MSYJD(MSYJDXH(nf-1)+1 : MSYJDXH(nf))) = 1 !标记
            enddo
        enddo
        !标记边界网格:边界点连接的网格
        do i = 1,JDZS(WGTSZS)
            if(NIN(i) == 0) cycle
	        do j = JDLJWGXH(i-1)+1,JDLJWGXH(i)
	            m = JDLJWG(j); SFKY_WG(m) = -100001 !标记
	        enddo
        enddo
    enddo


    call GridPropertyMark()   !对所有的网格属性进行标记

    call BoundaryCellSlave()  !计算洞边界


    !检查网格的贡献单元是否属于不可用
    do m = 1,WGZS(WGTSZS)
        if(SFKY_WG(m) <= 1) cycle
        if(SFKY_WG(SFKY_WG(m)-1) /= 0) SFKY_WG(m) = -1  !从边界插值单元中剔除
    enddo

    !检查:每个可用的网格的所有邻居都必须要有贡献单元
    do m = 1,WGZS(WGTSZS)
         if(SFKY_WG(m) /= 0) cycle
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)   !循环每个网格面
            if(WGSYLJ(j) < 0) cycle
            if(SFKY_WG(WGSYLJ(j)) == 1) exit
        enddo
    enddo


    !如果面连接的两个网格均不可用
    SFKY_M(:) = 0
    do nf = 1,MZS(WGTSZS)
        if(MLJWG(2,nf) < 0) then
            if(SFKY_WG(MLJWG(1,nf)) /= 0) SFKY_M(nf) = 1  !标记不可用
        else
            if((SFKY_WG(MLJWG(1,nf)) /= 0) .and. (SFKY_WG(MLJWG(2,nf)) /= 0)) SFKY_M(nf) = 1  !标记不可用
        endif
    enddo


    !输出网格
    open(1,file = './Output/ChimeraGrid.plt')
    do k = 1,WGTSZS
        nf = 0   !计算不可用网格数目
        do m = WGZS(k-1)+1,WGZS(k)
            if(SFKY_WG(m) == 1) nf = nf+1
        enddo
        write(1,*) 'variables=x,y,z'   !输出文件头
        write(1,*) 'zone,n=',JDZS(k)-JDZS(k-1),',e= ',WGZS(k)-WGZS(k-1)-nf,',f=fepoint,et=brick'
        do i = JDZS(k-1)+1,JDZS(k)   !输出坐标
            write(1,*) ZB_JD(:,i)
        enddo
        do m = WGZS(k-1)+1,WGZS(k)   !输出网格拓扑
            if(SFKY_WG(m) == 1) cycle

            do j = 1,WGSYJDXH(m)-WGSYJDXH(m-1)
                GRDNOD(j) = WGSYJD(WGSYJDXH(m-1)+j)-JDZS(k-1)
            enddo
            if(j >= 9) write(1,*) GRDNOD(1:8)   !不同网格拓扑分类
            if(j == 7) write(1,*) GRDNOD(1),GRDNOD(1:3),GRDNOD(4),GRDNOD(4:6)
            if(j == 6) write(1,*) GRDNOD(1:4),GRDNOD(5),GRDNOD(5),GRDNOD(5),GRDNOD(5)
            if(j == 5) write(1,*) GRDNOD(1),GRDNOD(1:3),GRDNOD(4),GRDNOD(4),GRDNOD(4),GRDNOD(4)   !四面体
        enddo
    enddo
    close(1)
    !输出嵌套边界网格
    open(1,file = './Output/ChimeraBoundGrid.plt')
    do k = 1,WGTSZS
        nf = 0   !计算不可用网格数目
        do m = WGZS(k-1)+1,WGZS(k)
            if(SFKY_WG(m) > 1) nf = nf+1
        enddo
        write(1,*) 'variables=x,y,z'   !输出文件头
        write(1,*) 'zone,n=',JDZS(k)-JDZS(k-1),',e= ',nf,',f=fepoint,et=brick'
        do i = JDZS(k-1)+1,JDZS(k)   !输出坐标
            write(1,*) ZB_JD(:,i)
        enddo
        do m = WGZS(k-1)+1,WGZS(k)   !输出网格拓扑
            if(SFKY_WG(m) <= 1) cycle

            do j = 1,WGSYJDXH(m)-WGSYJDXH(m-1)
                GRDNOD(j) = WGSYJD(WGSYJDXH(m-1)+j)-JDZS(k-1)
            enddo
            if(j >= 9) write(1,*) GRDNOD(1:8)   !不同网格拓扑分类
            if(j == 7) write(1,*) GRDNOD(1),GRDNOD(1:3),GRDNOD(4),GRDNOD(4:6)
            if(j == 6) write(1,*) GRDNOD(1:4),GRDNOD(5),GRDNOD(5),GRDNOD(5),GRDNOD(5)
            if(j == 5) write(1,*) GRDNOD(1),GRDNOD(1:3),GRDNOD(4),GRDNOD(4),GRDNOD(4),GRDNOD(4)   !四面体
        enddo
    enddo
    close(1)
end subroutine ChimeraGridMain
