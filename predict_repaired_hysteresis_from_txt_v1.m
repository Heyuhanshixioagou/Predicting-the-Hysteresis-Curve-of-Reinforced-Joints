%% predict_repaired_hysteresis_from_txt_v1.m
% ------------------------------------------------------------
% 功能：
%   已知：
%     1) 加固后目标骨架曲线：target_skeleton.txt，两列 [theta, M]
%     2) 一条参考滞回曲线：raw_hysteresis.txt，两列 [theta, M]
%
%   程序自动：
%     1) 从参考滞回曲线识别每一圈滞回环；
%     2) 计算每一圈耗能面积；
%     3) 将每一圈滞回环作为模板；
%     4) 按目标骨架曲线修正每一圈正负峰值；
%     5) 可选：在不移动峰值点的前提下，修正每圈面积；
%     6) 输出预测加固后滞回曲线。
%
% 输入文件格式：
%   raw_hysteresis.txt
%       第一列 theta，第二列 M
%
%   target_skeleton.txt
%       第一列 theta，第二列 M
%       建议同时包含负向和正向骨架，例如：
%           -0.85012   -34541.7
%           -0.62835   -33785.6
%            0          0
%            0.62835    33821.4
%            0.85012    34653.3
%
% 输出：
%   predicted_repaired_hysteresis.txt
%   identified_loop_energy.csv
%   predicted_loop_energy.csv
%   target_skeleton_used.csv
% ------------------------------------------------------------

clear; clc; close all;

%% ========== 0. 文件名设置 ==========
cfg.hysteresisFile = 'raw_hysteresis.txt';
cfg.targetSkeletonFile = 'target_skeleton.txt';

% 可选：外部目标耗能文件，两列 [Amplitude, Energy]。
% 若留空，则默认使用 raw_hysteresis.txt 自动计算的每圈耗能作为目标耗能。
cfg.targetEnergyFile = '';

%% ========== 1. 预测控制参数 ==========
% 跳过前 N 个完整滞回环。若前几圈基本是弹性段，不想参与预测，可以设为 3 或更大。
cfg.skipFirstLoops = 8;

% 删除小于某个幅值的加载级；不启用则设为 []。
% 例如从 0.005 以后开始预测：cfg.minPredictAmp = 0.005;
cfg.minPredictAmp = [0.005];

% 手动删除某些幅值；不启用则设为 []。
% 例如 cfg.deleteAmp = [0.00205 0.00329];
cfg.deleteAmp = [];

% 只保留指定幅值；不启用则设为 []。
% 例如 cfg.keepAmp = [0.00575 0.00822 0.01316];
cfg.keepAmp = [];

% 幅值匹配容差。
cfg.ampMatchTol = 1e-5;

% 是否强制每一圈峰值都落在目标骨架曲线上。
% true：每一圈正负峰值都映射到目标骨架点；
% false：同一幅值下按整体骨架比例映射，形状更接近原始模板。
cfg.forceEachLoopPeakToSkeleton = true;

% 是否匹配耗能面积。
% true：在峰值点不动的前提下，尝试调整环的开合程度，使面积接近目标耗能；
% false：只按目标骨架映射，不强制面积。
% 建议第一次运行设为 false 检查形状，需要同时满足耗能时再设为 true。
cfg.matchEnergy = false;

% 是否在不同滞回环之间插入 NaN，避免绘图时不同循环之间出现连接线。
cfg.insertNaNBetweenLoops = true;

% 是否打印中间结果。
cfg.printInfo = true;

%% ========== 2. 滞回环识别参数 ==========
opt.zeroTol       = 1e-10;    % 精确零点容差
opt.minAmp        = 1e-8;     % 小于该幅值的半圈视为噪声
opt.ampRound      = 5;        % 幅值归并小数位数
opt.ampPairRelTol = 0.15;     % 相邻半圈配对相对容差
opt.ampPairAbsTol = 1e-5;     % 相邻半圈配对绝对容差

%% ========== 3. 读取参考滞回曲线 ==========
raw = readmatrix(cfg.hysteresisFile);
raw = raw(all(~isnan(raw),2), :);

thetaRaw = raw(:,1);
MRaw     = raw(:,2);

%% ========== 4. 自动识别每一圈滞回环并计算耗能 ==========
[halfTbl, loopTblAll] = extract_loops_by_zero_crossing(thetaRaw, MRaw, opt);
[loopTbl, amp, nCycle, areaMat] = filter_and_rebuild_loops(loopTblAll, cfg, opt);

if isempty(loopTbl)
    error('筛选后没有剩余滞回环。请检查 skipFirstLoops / minPredictAmp / deleteAmp / keepAmp。');
end

if ~isempty(cfg.targetEnergyFile)
    areaMat = read_target_energy_file(cfg.targetEnergyFile, amp, nCycle, areaMat);
end

if cfg.printInfo
    fprintf('\n识别出的加载幅值和循环次数：\n');
    disp(table(amp, nCycle, 'VariableNames', {'Amplitude','CycleCount'}));

    fprintf('\n筛选后每圈耗能：\n');
    disp(loopTbl(:, {'LoopID','Amplitude','CycleInLevel','Area'}));
end

%% ========== 5. 读取加固后目标骨架曲线 ==========
targetSkel = read_target_skeleton(cfg.targetSkeletonFile);

MposTarget = interp_skeleton(targetSkel.thetaPos, targetSkel.Mpos, amp);
MnegTarget = interp_skeleton(targetSkel.thetaNegAbs, targetSkel.Mneg, amp);

targetTable = table(amp(:), MposTarget(:), MnegTarget(:), ...
    'VariableNames', {'Amplitude','MposTarget','MnegTarget'});

if cfg.printInfo
    fprintf('\n用于预测的目标骨架点：\n');
    disp(targetTable);
end

%% ========== 6. 提取参考滞回曲线自身骨架 ==========
sourceSkel = extract_skeleton_from_selected_loops(loopTbl, amp);

if cfg.printInfo
    fprintf('\n从参考滞回曲线提取的骨架：\n');
    disp(table(amp(:), sourceSkel.Mpos(:), -sourceSkel.MnegAbs(:), ...
        'VariableNames', {'Amplitude','MposSource','MnegSource'}));
end

%% ========== 7. 预测加固后滞回曲线 ==========
[thetaPred, MPred, predInfo] = predict_by_template_mapping( ...
    loopTbl, amp, areaMat, sourceSkel, MposTarget, MnegTarget, cfg);

%% ========== 8. 绘图 ==========
figure('Color','w');
plot(thetaRaw, MRaw, '-', 'LineWidth', 0.8); hold on;
plot(thetaPred, MPred, '-', 'LineWidth', 1.5);
grid on; box on;
xlabel('\theta');
ylabel('M');
title('Reference hysteresis and predicted repaired hysteresis');
legend('Reference hysteresis', 'Predicted repaired hysteresis', 'Location', 'best');

figure('Color','w');
plot(targetSkel.thetaPos, targetSkel.Mpos, 'ko-', 'LineWidth', 1.2); hold on;
plot(-targetSkel.thetaNegAbs, targetSkel.Mneg, 'ko-', 'LineWidth', 1.2);
plot(amp, MposTarget, 'rs', 'MarkerFaceColor', 'r');
plot(-amp, MnegTarget, 'bs', 'MarkerFaceColor', 'b');
grid on; box on;
xlabel('\theta');
ylabel('M');
title('Target skeleton curve and interpolated peak points');
legend('Target positive skeleton', 'Target negative skeleton', ...
       'Positive target points', 'Negative target points', ...
       'Location', 'best');

%% ========== 9. 导出结果 ==========
predictedCurve = [thetaPred, MPred];

writematrix(predictedCurve, 'predicted_repaired_hysteresis.txt');
writetable(strip_cell_columns(loopTbl), 'identified_loop_energy.csv');
writetable(predInfo.loopEnergyTable, 'predicted_loop_energy.csv');
writetable(targetTable, 'target_skeleton_used.csv');

disp('已导出 predicted_repaired_hysteresis.txt');
disp('已导出 identified_loop_energy.csv');
disp('已导出 predicted_loop_energy.csv');
disp('已导出 target_skeleton_used.csv');

%% ========================================================================
%                              local functions
% ========================================================================

function [halfTbl, loopTbl] = extract_loops_by_zero_crossing(theta, M, opt)
% 用 theta 的零点或零点穿越识别半圈，再将相邻正负半圈配成整圈。

    theta = theta(:);
    M = M(:);

    zeroEvents = struct('m', {}, 'leftIdx', {}, 'rightIdx', {});

    for i = 1:(numel(theta)-1)
        t1 = theta(i);
        t2 = theta(i+1);
        m1 = M(i);
        m2 = M(i+1);

        if abs(t1) <= opt.zeroTol
            zeroEvents(end+1).m = m1; %#ok<AGROW>
            zeroEvents(end).leftIdx = i;
            zeroEvents(end).rightIdx = i;
        end

        if t1 * t2 < 0
            alpha = -t1 / (t2 - t1);
            m0 = m1 + alpha * (m2 - m1);

            zeroEvents(end+1).m = m0; %#ok<AGROW>
            zeroEvents(end).leftIdx = i;
            zeroEvents(end).rightIdx = i + 1;
        end
    end

    if abs(theta(end)) <= opt.zeroTol
        zeroEvents(end+1).m = M(end);
        zeroEvents(end).leftIdx = numel(theta);
        zeroEvents(end).rightIdx = numel(theta);
    end

    if numel(zeroEvents) < 2
        error('没有检测到足够的零点或零点穿越。请确认 theta 是否跨过 0。');
    end

    keep = true(numel(zeroEvents),1);
    for k = 2:numel(zeroEvents)
        if zeroEvents(k).leftIdx == zeroEvents(k-1).leftIdx && ...
           zeroEvents(k).rightIdx == zeroEvents(k-1).rightIdx
            keep(k) = false;
        end
    end
    ze = zeroEvents(keep);

    halfID = [];
    halfDir = [];
    halfAmp = [];
    hStart = [];
    hEnd = [];
    hTheta = {};
    hM = {};

    h = 0;

    for k = 1:(numel(ze)-1)
        z1 = ze(k);
        z2 = ze(k+1);

        iStart = z1.rightIdx;
        iEnd   = z2.leftIdx;

        if iEnd < iStart
            continue;
        end

        thSeg = [0; theta(iStart:iEnd); 0];
        mSeg  = [z1.m; M(iStart:iEnd); z2.m];

        [thSeg, mSeg] = clean_segment_duplicates(thSeg, mSeg);

        A = max(abs(thSeg));

        if A < opt.minAmp
            continue;
        end

        [~, loc] = max(abs(thSeg));
        dirVal = sign(thSeg(loc));

        if dirVal == 0
            continue;
        end

        h = h + 1;
        halfID(h,1) = h;
        halfDir(h,1) = dirVal;
        halfAmp(h,1) = A;
        hStart(h,1) = iStart;
        hEnd(h,1) = iEnd;
        hTheta{h,1} = thSeg;
        hM{h,1} = mSeg;
    end

    if isempty(halfID)
        error('识别到了零点穿越，但没有识别到有效半圈。请减小 opt.minAmp。');
    end

    halfTbl = table(halfID, halfDir, halfAmp, hStart, hEnd, hTheta, hM, ...
        'VariableNames', {'HalfID','Direction','Amplitude','StartIndex','EndIndex','Theta','M'});

    loopID = [];
    loopAmp = [];
    loopArea = [];
    half1 = [];
    half2 = [];
    nHalf1 = [];
    lTheta = {};
    lM = {};

    i = 1;
    id = 0;

    while i <= height(halfTbl)-1
        d1 = halfTbl.Direction(i);
        d2 = halfTbl.Direction(i+1);

        A1 = halfTbl.Amplitude(i);
        A2 = halfTbl.Amplitude(i+1);

        ampClose = abs(A1 - A2) <= max(opt.ampPairAbsTol, opt.ampPairRelTol * max(A1, A2));

        if d1 * d2 < 0 && ampClose
            th1 = halfTbl.Theta{i};
            m1  = halfTbl.M{i};
            th2 = halfTbl.Theta{i+1};
            m2  = halfTbl.M{i+1};

            thLoop = [th1; th2(2:end)];
            mLoop  = [m1;  m2(2:end)];

            id = id + 1;
            loopID(id,1) = id;
            loopAmp(id,1) = round(max(A1,A2), opt.ampRound);
            loopArea(id,1) = polyarea(thLoop, mLoop);
            half1(id,1) = halfTbl.HalfID(i);
            half2(id,1) = halfTbl.HalfID(i+1);
            nHalf1(id,1) = numel(th1);
            lTheta{id,1} = thLoop;
            lM{id,1} = mLoop;

            i = i + 2;
        else
            i = i + 1;
        end
    end

    if isempty(loopID)
        error('识别到了半圈，但没有成功配成整圈。可增大 opt.ampPairRelTol 或 opt.ampPairAbsTol。');
    end

    cycleInLevel = zeros(numel(loopID), 1);

    loopTbl = table(loopID, loopAmp, cycleInLevel, loopArea, half1, half2, nHalf1, lTheta, lM, ...
        'VariableNames', {'LoopID','Amplitude','CycleInLevel','Area','HalfID_1','HalfID_2','NHalf1','Theta','M'});
end

function [th, mm] = clean_segment_duplicates(th, mm)
% 删除连续重复的零位移点。

    if numel(th) <= 2
        return;
    end

    keep = true(numel(th),1);

    for i = 2:numel(th)
        if abs(th(i)) < 1e-14 && abs(th(i-1)) < 1e-14
            keep(i) = false;
        end
    end

    th = th(keep);
    mm = mm(keep);
end

function [loopTblUsed, amp, nCycle, areaMat] = filter_and_rebuild_loops(loopTblAll, cfg, opt)
% 筛选滞回环，并重建循环编号和面积矩阵。

    loopTblUsed = loopTblAll;

    if cfg.skipFirstLoops > 0
        if height(loopTblUsed) > cfg.skipFirstLoops
            loopTblUsed = loopTblUsed((cfg.skipFirstLoops+1):end, :);
        else
            loopTblUsed = loopTblUsed([], :);
        end
    end

    if ~isempty(cfg.minPredictAmp)
        loopTblUsed = loopTblUsed(loopTblUsed.Amplitude >= cfg.minPredictAmp - cfg.ampMatchTol, :);
    end

    if ~isempty(cfg.deleteAmp)
        keep = true(height(loopTblUsed), 1);
        for k = 1:numel(cfg.deleteAmp)
            keep = keep & abs(loopTblUsed.Amplitude - cfg.deleteAmp(k)) > cfg.ampMatchTol;
        end
        loopTblUsed = loopTblUsed(keep, :);
    end

    if ~isempty(cfg.keepAmp)
        keep = false(height(loopTblUsed), 1);
        for k = 1:numel(cfg.keepAmp)
            keep = keep | abs(loopTblUsed.Amplitude - cfg.keepAmp(k)) <= cfg.ampMatchTol;
        end
        loopTblUsed = loopTblUsed(keep, :);
    end

    if isempty(loopTblUsed)
        amp = [];
        nCycle = [];
        areaMat = [];
        return;
    end

    amp = unique(loopTblUsed.Amplitude, 'stable');
    nLevel = numel(amp);
    nCycle = zeros(nLevel, 1);
    cycleInLevel = zeros(height(loopTblUsed), 1);

    for j = 1:nLevel
        idx = find(abs(loopTblUsed.Amplitude - amp(j)) < 10^(-opt.ampRound));
        nCycle(j) = numel(idx);
        cycleInLevel(idx) = (1:numel(idx)).';
    end

    loopTblUsed.CycleInLevel = cycleInLevel;

    maxCycle = max(nCycle);
    areaMat = nan(nLevel, maxCycle);

    for j = 1:height(loopTblUsed)
        levelID = find(abs(amp - loopTblUsed.Amplitude(j)) < 10^(-opt.ampRound), 1);
        cID = loopTblUsed.CycleInLevel(j);
        areaMat(levelID, cID) = loopTblUsed.Area(j);
    end
end

function targetSkel = read_target_skeleton(fileName)
% 读取两列目标骨架曲线，并拆分为正负向骨架。
% 正向：theta >= 0
% 负向：theta <= 0，内部用 abs(theta) 做插值横坐标，M 保留负值。

    S = readmatrix(fileName);
    S = S(all(~isnan(S),2), :);

    th = S(:,1);
    mm = S(:,2);

    posIdx = th >= 0;
    negIdx = th <= 0;

    thPos = th(posIdx);
    mPos = mm(posIdx);

    thNegAbs = abs(th(negIdx));
    mNeg = mm(negIdx);

    if isempty(thPos) && ~isempty(thNegAbs)
        thPos = thNegAbs;
        mPos = abs(mNeg);
    end

    if isempty(thNegAbs) && ~isempty(thPos)
        thNegAbs = thPos;
        mNeg = -abs(mPos);
    end

    [thPos, mPos] = unique_skeleton_points(thPos, mPos, 'pos');
    [thNegAbs, mNeg] = unique_skeleton_points(thNegAbs, mNeg, 'neg');

    if isempty(thPos) || thPos(1) > 0
        thPos = [0; thPos(:)];
        mPos = [0; mPos(:)];
    else
        mPos(1) = 0;
    end

    if isempty(thNegAbs) || thNegAbs(1) > 0
        thNegAbs = [0; thNegAbs(:)];
        mNeg = [0; mNeg(:)];
    else
        mNeg(1) = 0;
    end

    targetSkel.thetaPos = thPos(:);
    targetSkel.Mpos = mPos(:);
    targetSkel.thetaNegAbs = thNegAbs(:);
    targetSkel.Mneg = mNeg(:);
end

function [xu, yu] = unique_skeleton_points(x, y, modeName)
% 对相同转角的骨架点去重。正向取最大 M，负向取最小 M。

    x = x(:);
    y = y(:);

    [x, order] = sort(x);
    y = y(order);

    [xu, ~, ic] = unique(x, 'stable');
    yu = zeros(size(xu));

    for i = 1:numel(xu)
        vals = y(ic == i);

        if strcmpi(modeName, 'pos')
            yu(i) = max(vals);
        else
            yu(i) = min(vals);
        end
    end
end

function yq = interp_skeleton(x, y, xq)
% 线性插值，超出范围时采用端点值，不外推发散。

    x = x(:);
    y = y(:);
    xq = xq(:);

    yq = interp1(x, y, xq, 'linear', 'extrap');

    yq(xq < min(x)) = y(1);
    yq(xq > max(x)) = y(end);
end

function skel = extract_skeleton_from_selected_loops(loopTbl, amp)
% 从参考滞回曲线中提取每一级正负向峰值，作为模板映射的原始骨架。

    amp = amp(:);
    Mpos = nan(size(amp));
    MnegAbs = nan(size(amp));

    for i = 1:numel(amp)
        A = amp(i);
        idxLoop = find(abs(loopTbl.Amplitude - A) <= max(1e-12, 1e-6 * max(abs(amp))));

        thetaPool = [];
        MPool = [];

        for j = 1:numel(idxLoop)
            thetaPool = [thetaPool; loopTbl.Theta{idxLoop(j)}];
            MPool = [MPool; loopTbl.M{idxLoop(j)}];
        end

        posMask = thetaPool > 0;
        negMask = thetaPool < 0;

        if any(posMask)
            Mpos(i) = max(MPool(posMask));
        else
            Mpos(i) = max(MPool);
        end

        if any(negMask)
            MnegAbs(i) = abs(min(MPool(negMask)));
        else
            MnegAbs(i) = abs(min(MPool));
        end
    end

    skel.Mpos = Mpos;
    skel.MnegAbs = MnegAbs;
end

function [thetaPred, MPred, predInfo] = predict_by_template_mapping( ...
    loopTbl, amp, areaMat, sourceSkel, MposTarget, MnegTarget, cfg)
% 以每一圈原始滞回环为模板，映射到目标骨架。
% 映射方式为纵向仿射：
%   M_new = centerNew + scale * (M_old - centerOld)
% 若 cfg.matchEnergy = true，则在峰值点不动的条件下，通过 bubble 修正环面积。

    thetaPred = [];
    MPred = [];

    loopIDCol = [];
    ampCol = [];
    cycleCol = [];
    rawAreaCol = [];
    predAreaBeforeCol = [];
    predAreaAfterCol = [];
    targetAreaCol = [];
    scaleCol = [];
    alphaEnergyCol = [];
    energyLimitedCol = [];

    for row = 1:height(loopTbl)
        A = loopTbl.Amplitude(row);
        levelID = find(abs(amp - A) <= max(1e-12, 1e-6 * max(abs(amp))), 1);

        if isempty(levelID)
            continue;
        end

        cID = loopTbl.CycleInLevel(row);

        th = loopTbl.Theta{row};
        mm = loopTbl.M{row};
        nHalf1 = loopTbl.NHalf1(row);

        Mp = MposTarget(levelID);
        Mn = MnegTarget(levelID);

        if cfg.forceEachLoopPeakToSkeleton
            posMask = th > 0;
            negMask = th < 0;

            if any(posMask)
                MposOld = max(mm(posMask));
            else
                MposOld = max(mm);
            end

            if any(negMask)
                MnegOld = min(mm(negMask));
            else
                MnegOld = min(mm);
            end
        else
            MposOld = sourceSkel.Mpos(levelID);
            MnegOld = -sourceSkel.MnegAbs(levelID);
        end

        denom = MposOld - MnegOld;

        if abs(denom) < eps
            scaleAffine = 1.0;
            centerOld = 0;
            centerNew = 0;
        else
            scaleAffine = (Mp - Mn) / denom;
            centerOld = 0.5 * (MposOld + MnegOld);
            centerNew = 0.5 * (Mp + Mn);
        end

        mmPred = centerNew + scaleAffine .* (mm - centerOld);

        % 峰值限幅，避免数值轻微越界
        mmPred = min(mmPred, Mp);
        mmPred = max(mmPred, Mn);

        predAreaBefore = polyarea(th, mmPred);
        targetArea = areaMat(levelID, cID);

        alphaEnergy = 0;
        wasLimited = false;

        if cfg.matchEnergy && ~isnan(targetArea)
            [mmPred, alphaEnergy, wasLimited] = adjust_loop_area_peak_preserving( ...
                th, mmPred, nHalf1, targetArea, Mn, Mp);
        end

        predAreaAfter = polyarea(th, mmPred);

        if cfg.insertNaNBetweenLoops && ~isempty(thetaPred)
            thetaPred = [thetaPred; NaN];
            MPred = [MPred; NaN];
        end

        thetaPred = [thetaPred; th];
        MPred = [MPred; mmPred];

        loopIDCol(end+1,1) = loopTbl.LoopID(row);
        ampCol(end+1,1) = A;
        cycleCol(end+1,1) = cID;
        rawAreaCol(end+1,1) = loopTbl.Area(row);
        predAreaBeforeCol(end+1,1) = predAreaBefore;
        predAreaAfterCol(end+1,1) = predAreaAfter;
        targetAreaCol(end+1,1) = targetArea;
        scaleCol(end+1,1) = scaleAffine;
        alphaEnergyCol(end+1,1) = alphaEnergy;
        energyLimitedCol(end+1,1) = wasLimited;
    end

    predInfo.loopEnergyTable = table(loopIDCol, ampCol, cycleCol, ...
        rawAreaCol, targetAreaCol, predAreaBeforeCol, predAreaAfterCol, ...
        scaleCol, alphaEnergyCol, energyLimitedCol, ...
        'VariableNames', {'LoopID','Amplitude','Cycle','RawArea','TargetArea', ...
        'PredAreaBeforeEnergyMatch','PredAreaAfterEnergyMatch', ...
        'AffineScale','EnergyAlpha','EnergyLimited'});
end

function [Mout, alphaUsed, wasLimited] = adjust_loop_area_peak_preserving( ...
    theta, M, nHalf1, targetArea, Mn, Mp)
% 在不移动每个半圈的起点、峰值点、终点的前提下，调整环面积。
% M_new = M + alpha * h，其中 h 在峰值和 0 点为 0。

    Mout = M;
    alphaUsed = 0;
    wasLimited = false;

    if isnan(targetArea) || targetArea < 0
        return;
    end

    area0 = polyarea(theta, M);

    if abs(area0 - targetArea) <= max(1e-10, 1e-4 * max(targetArea, 1))
        return;
    end

    h = make_loop_bubble(theta, nHalf1);

    if all(abs(h) < eps)
        return;
    end

    areaPlus = polyarea(theta, M + h);

    if areaPlus < area0
        h = -h;
        areaPlus = polyarea(theta, M + h);
    end

    dArea = areaPlus - area0;

    if abs(dArea) < eps
        return;
    end

    alpha = (targetArea - area0) / dArea;

    lower = -inf;
    upper = inf;

    for i = 1:numel(M)
        if abs(h(i)) < eps
            continue;
        end

        a1 = (Mn - M(i)) / h(i);
        a2 = (Mp - M(i)) / h(i);

        lower = max(lower, min(a1, a2));
        upper = min(upper, max(a1, a2));
    end

    alphaClamped = min(max(alpha, lower), upper);

    if abs(alphaClamped - alpha) > 1e-8 * max(1, abs(alpha))
        wasLimited = true;
    end

    Mout = M + alphaClamped .* h;
    Mout = min(Mout, Mp);
    Mout = max(Mout, Mn);

    alphaUsed = alphaClamped;
end

function h = make_loop_bubble(theta, nHalf1)
% 生成峰值保持的 bubble 函数。第一半圈和第二半圈符号相反。

    n = numel(theta);
    h = zeros(n,1);

    nHalf1 = min(max(nHalf1, 2), n);

    idx1 = 1:nHalf1;
    idx2 = nHalf1:n;

    h(idx1) = h(idx1) + make_half_bubble(theta(idx1));
    h(idx2) = h(idx2) - make_half_bubble(theta(idx2));
end

function hb = make_half_bubble(thetaHalf)
% 半圈 bubble：起点、峰值点、终点均为 0。

    thetaHalf = thetaHalf(:);
    n = numel(thetaHalf);
    hb = zeros(n,1);

    if n < 4
        return;
    end

    [~, ip] = max(abs(thetaHalf));

    if ip > 1
        t1 = linspace(0, 1, ip).';
        hb(1:ip) = sin(pi * t1);
    end

    if ip < n
        t2 = linspace(0, 1, n - ip + 1).';
        hb(ip:n) = sin(pi * t2);
    end

    hb(1) = 0;
    hb(ip) = 0;
    hb(end) = 0;
end

function areaMat = read_target_energy_file(fileName, amp, nCycle, areaMatOld)
% 可选读取外部目标耗能文件。支持两列格式 [Amplitude, Energy]，同一幅值下所有循环使用同一目标耗能。

    E = readmatrix(fileName);
    E = E(all(~isnan(E),2), :);

    if size(E,2) < 2
        error('targetEnergyFile 至少需要两列：[Amplitude, Energy]。');
    end

    ampE = E(:,1);
    valE = E(:,2);

    areaMat = areaMatOld;

    for i = 1:numel(amp)
        eTarget = interp1(ampE, valE, amp(i), 'linear', 'extrap');

        for c = 1:nCycle(i)
            areaMat(i,c) = eTarget;
        end
    end
end

function tblOut = strip_cell_columns(tblIn)
% 删除 cell 列，方便写入 csv。

    tblOut = tblIn;
    varNames = tblOut.Properties.VariableNames;
    removeNames = {};

    for i = 1:numel(varNames)
        if iscell(tblOut.(varNames{i}))
            removeNames{end+1} = varNames{i}; %#ok<AGROW>
        end
    end

    if ~isempty(removeNames)
        tblOut(:, removeNames) = [];
    end
end
