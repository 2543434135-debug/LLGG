function Oct = GenOctree(OriginBin, maxDepth, minSize, Geometry)
%==========================================================================
% GenOctree - 基于 STL 几何的八叉树递归划分（激进优化版）
% 主要优化:
% 1) 预分配 + 块扩容
% 2) 候选三角面集合下推（child 只判 parent 的候选）
% 3) 严格盒-三角形 SAT 相交测试（避免采样漏判）
%==========================================================================

    %% ---- 几何预处理 ----
    if ~isfield(Geometry, 'vertices')
        error('Geometry.vertices 不存在。');
    end

    if isfield(Geometry, 'faces')
        tri = Geometry.faces;
    elseif isfield(Geometry, 'facets')
        tri = Geometry.facets;
    else
        error('Geometry.faces/facets 不存在，无法执行严格盒-三角形相交判定。');
    end

    V = Geometry.vertices;
    F = tri;

    Geometry.bbox_min = min(V, [], 1);
    Geometry.bbox_max = max(V, [], 1);

    % 预计算三角面 AABB
    T1 = V(F(:,1), :);
    T2 = V(F(:,2), :);
    T3 = V(F(:,3), :);
    triMin = min(min(T1, T2), T3);
    triMax = max(max(T1, T2), T3);

    nTri = size(F, 1);
    allTriIdx = int32((1:nTri).');

    %% ---- 结果缓存 ----
    EST_LEAVES = 50000;
    CHECK_DUP_VERTS = false; % 调试开关：true 时检查叶子8顶点唯一性
    rawCells = zeros(EST_LEAVES, 8, 'int32');
    rawParents = zeros(EST_LEAVES, 1, 'int32');
    rawTypes = zeros(EST_LEAVES, 1, 'int32');
    rawPoints = zeros(EST_LEAVES * 8, 3);

    leafCount = 0;
    pointCount = 0;
    offset = int32(size(OriginBin.points, 1));

    %% ---- 根盒遍历 ----
    for iBin = 1:size(OriginBin.cells, 1)
        BinPts = OriginBin.points(OriginBin.cells(iBin,:), :);
        SubdivideBin(BinPts, int32(iBin), int32(0), allTriIdx);
    end

    %% ---- 去重映射 ----
    rawCells = rawCells(1:leafCount, :);
    rawParents = rawParents(1:leafCount);
    rawTypes = rawTypes(1:leafCount);
    rawPoints = rawPoints(1:pointCount, :);

    allPoints = [OriginBin.points; rawPoints];
    [Oct.points, ~, ic] = unique(round(allPoints, 12), 'rows', 'stable');

    Oct.cells = ic(rawCells);
    Oct.parents = rawParents;
    Oct.type = rawTypes;

    %% ====================================================================
    function SubdivideBin(BinPts, parentID, depth, triIdx)
        boxMin = min(BinPts, [], 1);
        boxMax = max(BinPts, [], 1);
        boxSize = max(boxMax - boxMin);

        [isIntersect, childTriIdx] = ClassifyBoxStrict(BinPts, boxMin, boxMax, triIdx);

        if isIntersect ~= 1 || depth >= maxDepth || boxSize <= minSize
            StoreLeaf(BinPts, parentID, isIntersect);
            return;
        end

        ChildBins = SplitBin(boxMin, boxMax);
        for k = 1:8
            SubdivideBin(ChildBins{k}, parentID, depth + 1, childTriIdx{k});
        end
    end

    %% ====================================================================
    function StoreLeaf(BinPts, parentID, binType)
        if CHECK_DUP_VERTS && size(unique(BinPts, 'rows'), 1) ~= 8
            warning('检测到重复顶点坐标，已自动跳过');
            return;
        end

        if leafCount >= size(rawCells, 1)
            currSize = size(rawCells, 1);
            rawCells(currSize*2, 8) = 0;
            rawParents(currSize*2, 1) = 0;
            rawTypes(currSize*2, 1) = 0;
            rawPoints(currSize*2 * 8, 3) = 0;
        end

        leafCount = leafCount + 1;
        rawParents(leafCount) = parentID;
        rawTypes(leafCount) = binType;

        idxStart = pointCount + 1;
        idxEnd = pointCount + 8;
        rawPoints(idxStart:idxEnd, :) = BinPts;
        rawCells(leafCount, :) = int32(idxStart:idxEnd) + offset;

        pointCount = pointCount + 8;
    end

    %% ====================================================================
    function ChildBins = SplitBin(xmin, xmax)
        xc = (xmin + xmax) / 2;

        x0 = xmin(1); x1 = xc(1); x2 = xmax(1);
        y0 = xmin(2); y1 = xc(2); y2 = xmax(2);
        z0 = xmin(3); z1 = xc(3); z2 = xmax(3);

        ChildBins = {
            [x0 y0 z0; x1 y0 z0; x1 y1 z0; x0 y1 z0; x0 y0 z1; x1 y0 z1; x1 y1 z1; x0 y1 z1];
            [x1 y0 z0; x2 y0 z0; x2 y1 z0; x1 y1 z0; x1 y0 z1; x2 y0 z1; x2 y1 z1; x1 y1 z1];
            [x0 y1 z0; x1 y1 z0; x1 y2 z0; x0 y2 z0; x0 y1 z1; x1 y1 z1; x1 y2 z1; x0 y2 z1];
            [x1 y1 z0; x2 y1 z0; x2 y2 z0; x1 y2 z0; x1 y1 z1; x2 y1 z1; x2 y2 z1; x1 y2 z1];
            [x0 y0 z1; x1 y0 z1; x1 y1 z1; x0 y1 z1; x0 y0 z2; x1 y0 z2; x1 y1 z2; x0 y1 z2];
            [x1 y0 z1; x2 y0 z1; x2 y1 z1; x1 y1 z1; x1 y0 z2; x2 y0 z2; x2 y1 z2; x1 y1 z2];
            [x0 y1 z1; x1 y1 z1; x1 y2 z1; x0 y2 z1; x0 y1 z2; x1 y1 z2; x1 y2 z2; x0 y2 z2];
            [x1 y1 z1; x2 y1 z1; x2 y2 z1; x1 y2 z1; x1 y1 z2; x2 y1 z2; x2 y2 z2; x1 y2 z2]
        };
    end

    %% ====================================================================
    function [type, childTriIdx] = ClassifyBoxStrict(boxVerts, bmin, bmax, triIdx)
        % 返回: type 0内 /1相交 /2外
        childTriIdx = cell(8,1);

        % 几何体 AABB 快速排除
        if any(bmax < Geometry.bbox_min) || any(bmin > Geometry.bbox_max)
            type = 2;
            return;
        end

        % 候选三角面筛选：tri AABB 与 box AABB 重叠
        tMin = triMin(triIdx, :);
        tMax = triMax(triIdx, :);
        overlap = all(tMax >= bmin, 2) & all(tMin <= bmax, 2);
        localTri = triIdx(overlap);

        % 严格盒-三角形相交
        ctr = mean(boxVerts, 1);
        hsz = (bmax - bmin) / 2;

        % 候选面为空，说明盒子不与边界接触；用中心点一次判内外（比8顶点更快）
        if isempty(localTri)
            if inpolyhedron(Geometry, ctr)
                type = 0;
            else
                type = 2;
            end
            return;
        end

        hasHit = false;
        for ii = 1:numel(localTri)
            t = localTri(ii);
            v0 = T1(t, :);
            v1 = T2(t, :);
            v2 = T3(t, :);
            if triBoxOverlapSAT(ctr, hsz, v0, v1, v2)
                hasHit = true;
                break;
            end
        end

        if hasHit
            type = 1;
            % 为 8 个子盒预分候选（进一步下推缩小候选集）
            C = SplitBin(bmin, bmax);
            ltMin = triMin(localTri, :);
            ltMax = triMax(localTri, :);
            for ck = 1:8
                cbmin = min(C{ck}, [], 1);
                cbmax = max(C{ck}, [], 1);
                ok = all(ltMax >= cbmin, 2) & all(ltMin <= cbmax, 2);
                childTriIdx{ck} = localTri(ok);
            end
        else
            % 无三角面穿透 -> 单元整体同侧。中心点一次判内外
            if inpolyhedron(Geometry, ctr)
                type = 0;
            else
                type = 2;
            end
        end
    end

    %% ====================================================================
    function hit = triBoxOverlapSAT(boxCenter, boxHalfSize, v0, v1, v2)
        % Akenine-Möller triangle-box overlap test (SAT)
        % 将三角形平移到盒中心坐标系
        v0 = v0 - boxCenter;
        v1 = v1 - boxCenter;
        v2 = v2 - boxCenter;

        e0 = v1 - v0;
        e1 = v2 - v1;
        e2 = v0 - v2;

        % 1) 9 个边叉轴
        if ~axisTests(e0, v0, v1, v2, boxHalfSize), hit = false; return; end
        if ~axisTests(e1, v0, v1, v2, boxHalfSize), hit = false; return; end
        if ~axisTests(e2, v0, v1, v2, boxHalfSize), hit = false; return; end

        % 2) 盒体坐标轴
        if max3(v0(1),v1(1),v2(1)) < -boxHalfSize(1) || min3(v0(1),v1(1),v2(1)) > boxHalfSize(1), hit = false; return; end
        if max3(v0(2),v1(2),v2(2)) < -boxHalfSize(2) || min3(v0(2),v1(2),v2(2)) > boxHalfSize(2), hit = false; return; end
        if max3(v0(3),v1(3),v2(3)) < -boxHalfSize(3) || min3(v0(3),v1(3),v2(3)) > boxHalfSize(3), hit = false; return; end

        % 3) 三角面法向
        n = cross(e0, e1);
        if ~planeBoxOverlap(n, v0, boxHalfSize)
            hit = false;
            return;
        end

        hit = true;
    end

    function ok = axisTests(e, v0, v1, v2, h)
        % 3 个轴: cross(e, [1,0,0]), cross(e, [0,1,0]), cross(e, [0,0,1])
        ax = [0, -e(3), e(2)];
        if ~satAxis(ax, v0, v1, v2, h), ok = false; return; end

        ay = [e(3), 0, -e(1)];
        if ~satAxis(ay, v0, v1, v2, h), ok = false; return; end

        az = [-e(2), e(1), 0];
        if ~satAxis(az, v0, v1, v2, h), ok = false; return; end

        ok = true;
    end

    function ok = satAxis(a, v0, v1, v2, h)
        if all(abs(a) < 1e-15)
            ok = true;
            return;
        end

        p0 = dot(v0, a);
        p1 = dot(v1, a);
        p2 = dot(v2, a);
        minP = min([p0 p1 p2]);
        maxP = max([p0 p1 p2]);

        r = h(1)*abs(a(1)) + h(2)*abs(a(2)) + h(3)*abs(a(3));
        ok = ~(minP > r || maxP < -r);
    end

    function ok = planeBoxOverlap(normal, vert, maxbox)
        vmin = zeros(1,3);
        vmax = zeros(1,3);

        for q = 1:3
            if normal(q) > 0
                vmin(q) = -maxbox(q) - vert(q);
                vmax(q) =  maxbox(q) - vert(q);
            else
                vmin(q) =  maxbox(q) - vert(q);
                vmax(q) = -maxbox(q) - vert(q);
            end
        end

        if dot(normal, vmin) > 0
            ok = false;
            return;
        end
        ok = dot(normal, vmax) >= 0;
    end

    function m = max3(a,b,c), m = max(a, max(b,c)); end
    function m = min3(a,b,c), m = min(a, min(b,c)); end
end
