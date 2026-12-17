%
%%

classdef Coloc
    
    methods (Static)

        %----------------------------- Puncta Methods -----------------------------

        %%
        function inputStruct = genQuantSpotColocInputStruct()
            inputStruct = struct();

            inputStruct.quantResA = [];
            inputStruct.quantResB = [];
            inputStruct.cellMask = [];
            inputStruct.nucMask = [];

            inputStruct.thA = 0;
            inputStruct.thB = 0;
            inputStruct.randomSeed = NaN;
            inputStruct.simMaskStrat = RNASim.MASK_STRAT_RAD;
            inputStruct.simMaskCutoff = 1.5;
            inputStruct.simMaskISnap = true;
            inputStruct.brightStDevs = 2;

            inputStruct.tryRadii = []; %Assumed to be in pixels/voxels
            inputStruct.zxRatio = 1.0;
            %inputStruct.nmPerXYPix = 1.0;
            inputStruct.ignoreDups = false;
        end

        %%
        function resStruct = genQuantSpotColocResultsSubStruct()
            resStruct = struct();

            resStruct.spotMtxA = [];
            resStruct.spotMtxB = [];

            resStruct.countsA = [];
            resStruct.countsB = [];
            resStruct.mindistsA = [];
            resStruct.mindistsB = [];

            resStruct.noSignalA = false;
            resStruct.noSignalB = false;
        end

        %%
        function resStruct = genQuantSpotColocResultsCellStruct()
            resStruct = struct();

            resStruct.cyto = Coloc.genQuantSpotColocResultsSubStruct();
            resStruct.nuc = Coloc.genQuantSpotColocResultsSubStruct();
            resStruct.fullCell = Coloc.genQuantSpotColocResultsSubStruct();

            resStruct.noSignalA = false; %Overrides substruct flags
            resStruct.noSignalB = false;
        end

        %%
        function [countsA, countsB] = countSpotsWithinRadii(spotCenters_chA, spotCenters_chB, tryRadii, zxRatio)
            maxRadius = max(tryRadii, [], 'all', 'omitnan');
            combo_table = RNACoords.calculateAllSpotDists(spotCenters_chA, spotCenters_chB, zxRatio, maxRadius);

            spotCountA = size(spotCenters_chA, 1);
            spotCountB = size(spotCenters_chB, 1);

            radCount = size(tryRadii, 2);
            altDim = size(tryRadii, 1);
            if altDim > radCount
                tryRadii = tryRadii';
                radCount = altDim;
            end
            clear altDim

            countsA = uint32(zeros(spotCountA, radCount));
            countsB = uint32(zeros(spotCountB, radCount));

            for i = 1:spotCountA
                hitBool = (combo_table{:, 'SpotA'} == i);
                if nnz(hitBool) > 0
                    subset = combo_table(hitBool, :);
                    for j = 1:radCount
                        radVal = tryRadii(j);
                        countsA(i,j) = nnz(subset{:, 'dist3'} <= radVal);
                    end
                end
            end
            
            for i = 1:spotCountB
                hitBool = (combo_table{:, 'SpotB'} == i);
                if nnz(hitBool) > 0
                    subset = combo_table(hitBool, :);
                    for j = 1:radCount
                        radVal = tryRadii(j);
                        countsB(i,j) = nnz(subset{:, 'dist3'} <= radVal);
                    end
                end
            end
        end

        %%
        function spotMinDist = findMinSignalDist(spotCenters_chA, signalMask_chB, zxRatio)
            %Spot list is just an x,y,z matrix

            spotCount = size(spotCenters_chA, 1);
            spotMinDist = zeros(1, spotCount);

            xdim = size(signalMask_chB, 2);
            ydim = size(signalMask_chB, 1);
            zdim = size(signalMask_chB, 3);

            [xmesh,ymesh,zmesh] = meshgrid(1:1:xdim,1:1:ydim,1:1:zdim);

            for s = 1:spotCount
                x = spotCenters_chA(s, 1);
                y = spotCenters_chA(s, 2);
                z = spotCenters_chA(s, 3);

                xx = (xmesh - x) .^ 2;
                yy = (ymesh - y) .^ 2;
                zz = ((zmesh - z) .* zxRatio) .^ 2;
                dist3 = sqrt(xx + yy + zz);

                dist3(~signalMask_chB) = NaN;
                spotMinDist(s) = min(dist3, [], 'all', 'omitnan');
            end
        end

        %%
        function qcolocRes = colocFromQuantData(inputStruct)
            cellCount = max(inputStruct.cellMask, [], 'all', 'omitnan');
            qcolocRes(cellCount) = Coloc.genQuantSpotColocResultsCellStruct();

            inputStruct.quantResA = RNAQuant.updateQuantCounts(...
                inputStruct.quantResA, inputStruct.ignoreDups, inputStruct.thA);
            inputStruct.quantResB = RNAQuant.updateQuantCounts(...
                inputStruct.quantResB, inputStruct.ignoreDups, inputStruct.thB);

            for c = 1:cellCount
                cellColocRes = Coloc.genQuantSpotColocResultsCellStruct();

                %Fetch quant data
                cellObjA = inputStruct.quantResA.cell_rna_data(c);
                cellObjB = inputStruct.quantResB.cell_rna_data(c);
                [X, Y, Z] = cellObjA.getCellBoxDims();

                %Make sure both channels have signal above threshold
                %Flag res and skip cell if not
                cellColocRes.noSignalA = ~cellObjA.hasSignalAboveThreshold(inputStruct.thA);
                cellColocRes.noSignalB = ~cellObjB.hasSignalAboveThreshold(inputStruct.thB);
                if cellColocRes.noSignalA | cellColocRes.noSignalB
                    qcolocRes(c) = cellColocRes;
                    continue;
                end

                %Fetch cell-specific masks
                myCellMask = (inputStruct.cellMask == c);
                myNucMask = and(myCellMask, inputStruct.nucMask);
                myCytoMask = and(myCellMask, ~inputStruct.nucMask);
                %Trim to cell box
                myNucMask = cellObjA.isolateCellBox(myNucMask);
                myCytoMask = cellObjA.isolateCellBox(myCytoMask);

                %Generate signal masks
                % simParamsA = cellObjA.getCloudSpotSimParams(...
                %     inputStruct.brightStDevs, inputStruct.quantResA.globalBrightTh, ...
                %     inputStruct.quantResA.globalSingleInt, ~inputStruct.ignoreDups, inputStruct.thA, []);
                % simParamsB = cellObjB.getCloudSpotSimParams(...
                %     inputStruct.brightStDevs, inputStruct.quantResB.globalBrightTh, ...
                %     inputStruct.quantResB.globalSingleInt, ~inputStruct.ignoreDups, inputStruct.thB, []);

                simParamsA = RNASim.genSpotGroupGenParamStruct();
                simParamsA.randomSeed = inputStruct.randomSeed;
                simParamsA.zAdj = inputStruct.zxRatio;
                simParamsA.simMaskStrat = inputStruct.simMaskStrat;
                simParamsA.simMaskCutoff = inputStruct.simMaskCutoff;
                simParamsA.simMaskISnap = inputStruct.simMaskISnap;
                simParamsA.filterDups = ~inputStruct.ignoreDups;
                simParamsA.brightStDevs = inputStruct.brightStDevs;
                simParamsA.globalSingleInt = inputStruct.quantResA.globalSingleInt;
                simParamsA.globalBrightTh = inputStruct.quantResA.globalBrightTh;

                simParamsB = simParamsA;
                simParamsB.globalSingleInt = inputStruct.quantResB.globalSingleInt;
                simParamsB.globalBrightTh = inputStruct.quantResB.globalBrightTh;

                [~, genSpotTableA, ~, simMaskA] = ...
                    RNASim.simCellSpots(cellObjA, inputStruct.thA, simParamsA);
                [~, genSpotTableB, ~, simMaskB] = ...
                    RNASim.simCellSpots(cellObjB, inputStruct.thB, simParamsB);

                %Update signal mask to cover all cloud area
                if ~isempty(cellObjA.clouds)
                    cloudLbl = cellObjA.getLabeledCloudMask();
                    simMaskA = or(simMaskA, cloudLbl > 0);
                    clear cloudLbl
                end
                if ~isempty(cellObjB.clouds)
                    cloudLbl = cellObjB.getLabeledCloudMask();
                    simMaskB = or(simMaskB, cloudLbl > 0);
                    clear cloudLbl
                end

                %Strip spot tables
                spotCount = size(genSpotTableA, 1);
                spotMtxA = NaN(spotCount, 3);
                spotMtxA(:,1) = genSpotTableA{:, 'center_x'};
                spotMtxA(:,2) = genSpotTableA{:, 'center_y'};
                spotMtxA(:,3) = genSpotTableA{:, 'center_z'};
                spotCount = size(genSpotTableB, 1);
                spotMtxB = NaN(spotCount, 3);
                spotMtxB(:,1) = genSpotTableB{:, 'center_x'};
                spotMtxB(:,2) = genSpotTableB{:, 'center_y'};
                spotMtxB(:,3) = genSpotTableB{:, 'center_z'};
                clear spotCount

                %Flag nuclear spots
                spotMtxA_i(:,1) = RNAUtils.roundAndClampMulti(spotMtxA(:,1), 1, X);
                spotMtxA_i(:,2) = RNAUtils.roundAndClampMulti(spotMtxA(:,2), 1, Y);
                spotMtxA_i(:,3) = RNAUtils.roundAndClampMulti(spotMtxA(:,3), 1, Z);
                spotMtxB_i(:,1) = RNAUtils.roundAndClampMulti(spotMtxB(:,1), 1, X);
                spotMtxB_i(:,2) = RNAUtils.roundAndClampMulti(spotMtxB(:,2), 1, Y);
                spotMtxB_i(:,3) = RNAUtils.roundAndClampMulti(spotMtxB(:,3), 1, Z);
                coord1A = sub2ind([Y X Z], spotMtxA_i(:,2), spotMtxA_i(:,1), spotMtxA_i(:,3));
                coord1B = sub2ind([Y X Z], spotMtxB_i(:,2), spotMtxB_i(:,1), spotMtxB_i(:,3));
                isNucA = myNucMask(coord1A);
                isNucB = myNucMask(coord1B);
                clear coord1A coord1B spotMtxA_i spotMtxB_i

                %!!! DEBUG !!!
                % rDat = uint8(simMaskA) .* 255.0;
                % gDat = uint8(simMaskB) .* 255.0;
                % bDat = uint8(myNucMask) .* 255.0;
                % rgbTest = uint8(zeros(Y, X, 3));
                % rgbTest(:,:,1) = max(rDat, [], 3, 'omitnan');
                % rgbTest(:,:,2) = max(gDat, [], 3, 'omitnan');
                % rgbTest(:,:,3) = max(bDat, [], 3, 'omitnan');
                % figure(4); clf;
                % imshow(rgbTest);
                % clear rDat gDat bDat rgbTest

                %Run min dists/counts at for full cell
                cellColocRes.fullCell.mindistsA = Coloc.findMinSignalDist(spotMtxA, simMaskB, inputStruct.zxRatio);
                %cellColocRes.fullCell.mindistsA = cellColocRes.fullCell.mindistsA .* inputStruct.nmPerXYPix;
                cellColocRes.fullCell.mindistsB = Coloc.findMinSignalDist(spotMtxB, simMaskA, inputStruct.zxRatio);
                %cellColocRes.fullCell.mindistsB = cellColocRes.fullCell.mindistsB .* inputStruct.nmPerXYPix;
                [cellColocRes.fullCell.countsA, cellColocRes.fullCell.countsB] = ...
                    Coloc.countSpotsWithinRadii(spotMtxA, spotMtxB, inputStruct.tryRadii, inputStruct.zxRatio);
                cellColocRes.fullCell.spotMtxA = spotMtxA;
                cellColocRes.fullCell.spotMtxB = spotMtxB;

                %Run for cyto
                cellColocRes.cyto.noSignalA = (nnz(~isNucA) < 1);
                cellColocRes.cyto.noSignalB = (nnz(~isNucB) < 1);
                if ~cellColocRes.cyto.noSignalA & ~cellColocRes.cyto.noSignalB
                    spotSubMtxA = spotMtxA(~isNucA, :);
                    spotSubMtxB = spotMtxB(~isNucB, :);
                    simSubMaskA = and(myCytoMask, simMaskA);
                    simSubMaskB = and(myCytoMask, simMaskB);
                    cellColocRes.cyto.mindistsA = Coloc.findMinSignalDist(spotSubMtxA, simSubMaskB, inputStruct.zxRatio);
                    cellColocRes.cyto.mindistsB = Coloc.findMinSignalDist(spotSubMtxB, simSubMaskA, inputStruct.zxRatio);
                    [cellColocRes.cyto.countsA, cellColocRes.cyto.countsB] = ...
                        Coloc.countSpotsWithinRadii(spotSubMtxA, spotSubMtxB, inputStruct.tryRadii, inputStruct.zxRatio);
                    cellColocRes.cyto.spotMtxA = spotSubMtxA;
                    cellColocRes.cyto.spotMtxB = spotSubMtxB;
                    clear spotSubMtxA spotSubMtxB simSubMaskA simSubMaskB
                end
               
                %Run for nuc
                cellColocRes.nuc.noSignalA = (nnz(isNucA) < 1);
                cellColocRes.nuc.noSignalB = (nnz(isNucB) < 1);
                if ~cellColocRes.nuc.noSignalA & ~cellColocRes.nuc.noSignalB
                    spotSubMtxA = spotMtxA(isNucA, :);
                    spotSubMtxB = spotMtxB(isNucB, :);
                    simSubMaskA = and(myNucMask, simMaskA);
                    simSubMaskB = and(myNucMask, simMaskB);
                    cellColocRes.nuc.mindistsA = Coloc.findMinSignalDist(spotSubMtxA, simSubMaskB, inputStruct.zxRatio);
                    cellColocRes.nuc.mindistsB = Coloc.findMinSignalDist(spotSubMtxB, simSubMaskA, inputStruct.zxRatio);
                    [cellColocRes.nuc.countsA, cellColocRes.nuc.countsB] = ...
                        Coloc.countSpotsWithinRadii(spotSubMtxA, spotSubMtxB, inputStruct.tryRadii, inputStruct.zxRatio);
                    cellColocRes.nuc.spotMtxA = spotSubMtxA;
                    cellColocRes.nuc.spotMtxB = spotSubMtxB;
                    clear spotSubMtxA spotSubMtxB simSubMaskA simSubMaskB
                end

                %Clean up
                clear isNucA isNucB spotMtxA spotMtxB
                clear simMaskA simMaskB myCellMask myNucMask myCytoMask
                clear genSpotTableA genSpotTableB simParamsA simParamsB
                clear cellObjA cellObjB
                clear X Y Z

                qcolocRes(c) = cellColocRes;
                clear cellColocRes
            end
        end

        %----------------------------- Raw Intensity Methods -----------------------------

        %%
        function resStruct = genLMResultsStruct()
            resStruct = struct();
            resStruct.slope = NaN;
            resStruct.icept = NaN;
            resStruct.rsq = NaN;

            resStruct.rsqRaw = [];
            resStruct.coeffRaw = table.empty();
        end

        %%
        function resStruct = genLMResultsSetStruct()
            resStruct = struct();
            resStruct.all = Coloc.genLMResultsStruct();
            resStruct.noBkg = Coloc.genLMResultsStruct();
            resStruct.over50 = Coloc.genLMResultsStruct();

            resStruct.bkgRedCutoff = NaN;
            resStruct.bkgGreenCutoff = NaN;

            resStruct.dataRed = [];
            resStruct.dataGreen = [];
        end

        %%
        function resStruct = genICLMResultsStruct()
            resStruct = struct();
            resStruct.cyto = Coloc.genLMResultsSetStruct();
            resStruct.nuc = Coloc.genLMResultsSetStruct();

            %resStruct.bkgHistoX = [];
            %resStruct.bkgHistoY = [];
            resStruct.bkgRed = [];
            resStruct.bkgGreen = [];
        end

        %%
        function resStruct = genICResultsStruct()
            resStruct = struct();
            resStruct.lmRaw = Coloc.genICLMResultsStruct();
            resStruct.lmRawCLim = Coloc.genICLMResultsStruct();
            resStruct.lmSmooth = Coloc.genICLMResultsStruct();
            resStruct.lmSmoothCLim = Coloc.genICLMResultsStruct();
            resStruct.lmBkgSub = Coloc.genICLMResultsStruct();
            resStruct.lmBkgSubCLim = Coloc.genICLMResultsStruct();
        end

        %%
        function chStruct = genChannelParamsStruct()
            chStruct = struct();
            chStruct.channelId = 0;
            chStruct.climMin = NaN;
            chStruct.climMax = NaN;
            chStruct.smclimMin = NaN;
            chStruct.smclimMax = NaN;
            chStruct.nbkgclimMin = NaN;
            chStruct.nbkgclimMax = NaN;
            %chStruct.bkgLevel = NaN;
            %chStruct.bkgLevelSmooth = NaN;
        end

        %%
        function paramStruct = genICParamsStruct()
            paramStruct = struct();
            paramStruct.chRed = Coloc.genChannelParamsStruct();
            paramStruct.chGreen = Coloc.genChannelParamsStruct();

            paramStruct.bkgFilterTh = 0.0005;
            paramStruct.bkgStdFactor = 10;
            paramStruct.localSmoothRad = 5;
            paramStruct.bkgSmoothRad = 20;
        end

        %%
        function lmStruct = coloc_internal_lmobj2resstruct(linmdl, lmStruct)
            if isempty(lmStruct)
                lmStruct = genLMResultsStruct();
            end
            lmStruct.coeffRaw = linmdl.Coefficients;
            lmStruct.rsqRaw = linmdl.Rsquared;
            lmStruct.slope = linmdl.Coefficients{'x1', 'Estimate'};
            lmStruct.icept = linmdl.Coefficients{'(Intercept)', 'Estimate'};
            lmStruct.rsq = linmdl.Rsquared.Adjusted;
        end

        %%
        function bkgLevel = coloc_internal_findBackground(datScaled, bkgMask, paramInfo)
            dd = datScaled(bkgMask)';
            voxCount = size(dd, 2);

            cutidx = voxCount - round(voxCount .* paramInfo.bkgFilterTh);
            dd_sort = sort(dd);
            d_th = dd_sort(cutidx);
            d_med = median(dd, 'all', 'omitnan');
            d_std = std(dd, 0, 'all', 'omitnan');
            d_th2 = d_med + (paramInfo.bkgStdFactor * d_std);
            if (d_th2 > d_th)
                d_th = d_th2;
            end

            bkgLevel = d_th;
        end

        %%
        function lmres = coloc_internal_doLMFit(redVoxels, greenVoxels, redBkg, greenBkg, lmres)
            if isempty(lmres)
                lmres = Coloc.genLMResultsSetStruct();
            end

            %All
            linmdl = fitlm(redVoxels, greenVoxels);
            lmres.all = Coloc.coloc_internal_lmobj2resstruct(linmdl, lmres.all);

            %Over background only
            rOkay = (redVoxels > redBkg);
            gOkay = (greenVoxels > greenBkg);
            keepBool = and(rOkay, gOkay);
            if nnz(keepBool) > 1
                rv = redVoxels(keepBool);
                gv = greenVoxels(keepBool);
                linmdl = fitlm(rv, gv);
                lmres.noBkg = Coloc.coloc_internal_lmobj2resstruct(linmdl, lmres.noBkg);
            end

            %Over 50% of max only
            rOkay = (redVoxels >= 0.5);
            gOkay = (greenVoxels >= 0.5);
            keepBool = and(rOkay, gOkay);
            if nnz(keepBool) > 1
                rv = redVoxels(keepBool);
                gv = greenVoxels(keepBool);
                linmdl = fitlm(rv, gv);
                lmres.over50 = Coloc.coloc_internal_lmobj2resstruct(linmdl, lmres.over50);
            end

            lmres.bkgRedCutoff = redBkg;
            lmres.bkgGreenCutoff = greenBkg;
        end

        %%
        function [globalRes, cellRes] = coloc_internal_doICLMOnScaledData(redDatScaled, greenDatScaled, cellMask, nucMask, paramInfo, cclip, returnDataPoints)
            if nargin < 6; cclip = false; end
            if nargin < 7; returnDataPoints = false; end

            cellCount = max(cellMask, [], 'all', 'omitnan');
            globalRes = Coloc.genICLMResultsStruct();
            cellRes(cellCount) = Coloc.genICLMResultsStruct();

            %Calculate background
            bkgMask = (cellMask == 0);
            bkgRed = Coloc.coloc_internal_findBackground(redDatScaled, bkgMask, paramInfo);
            bkgGreen = Coloc.coloc_internal_findBackground(greenDatScaled, bkgMask, paramInfo);
            if returnDataPoints
                globalRes.bkgRed = redDatScaled(bkgMask)';
                globalRes.bkgGreen = greenDatScaled(bkgMask)';
            end

            %Global
            cAnyMask = (cellMask ~= 0);
            ccMask = and(cAnyMask, ~nucMask);
            cnMask = and(cAnyMask, nucMask);
            rr = redDatScaled(ccMask)';
            gg = greenDatScaled(ccMask)';
            if cclip
                rclip = or((rr > 1.0), (rr < 0.0));
                gclip = or((gg > 1.0), (gg < 0.0));
                keepBool = and(~rclip, ~gclip);
                rr = rr(keepBool);
                gg = gg(keepBool);
                clear rclip gclip keepBool
            end
            globalRes.cyto = Coloc.coloc_internal_doLMFit(rr, gg, bkgRed, bkgGreen, globalRes.cyto);
            if returnDataPoints
                globalRes.cyto.dataRed = rr;
                globalRes.cyto.dataGreen = gg;
            end

            rr = redDatScaled(cnMask)';
            gg = greenDatScaled(cnMask)';
            if cclip
                rclip = or((rr > 1.0), (rr < 0.0));
                gclip = or((gg > 1.0), (gg < 0.0));
                keepBool = and(~rclip, ~gclip);
                rr = rr(keepBool);
                gg = gg(keepBool);
                clear rclip gclip keepBool
            end
            globalRes.nuc = Coloc.coloc_internal_doLMFit(rr, gg, bkgRed, bkgGreen, globalRes.nuc);
            if returnDataPoints
                globalRes.nuc.dataRed = rr;
                globalRes.nuc.dataGreen = gg;
            end

            %Per cell
            for c = 1:cellCount
                thisCellRes = cellRes(c);

                cMask = (cellMask == c);
                ccMask = and(cMask, ~nucMask);
                cnMask = and(cMask, nucMask);
                rr = redDatScaled(ccMask)';
                gg = greenDatScaled(ccMask)';
                if cclip
                    rclip = or((rr > 1.0), (rr < 0.0));
                    gclip = or((gg > 1.0), (gg < 0.0));
                    keepBool = and(~rclip, ~gclip);
                    rr = rr(keepBool);
                    gg = gg(keepBool);
                    clear rclip gclip keepBool
                end
                thisCellRes.cyto = Coloc.coloc_internal_doLMFit(rr, gg, bkgRed, bkgGreen, thisCellRes.cyto);
                if returnDataPoints
                    thisCellRes.cyto.dataRed = rr;
                    thisCellRes.cyto.dataGreen = gg;
                end

                rr = redDatScaled(cnMask)';
                gg = greenDatScaled(cnMask)';
                if cclip
                    rclip = or((rr > 1.0), (rr < 0.0));
                    gclip = or((gg > 1.0), (gg < 0.0));
                    keepBool = and(~rclip, ~gclip);
                    rr = rr(keepBool);
                    gg = gg(keepBool);
                    clear rclip gclip keepBool
                end
                thisCellRes.nuc = Coloc.coloc_internal_doLMFit(rr, gg, bkgRed, bkgGreen, thisCellRes.nuc);
                if returnDataPoints
                    thisCellRes.nuc.dataRed = rr;
                    thisCellRes.nuc.dataGreen = gg;
                end

                cellRes(c) = thisCellRes;
            end
        end

        %%
        function [paramInfo, globalRes, cellRes] = quantRawIntensityColoc(chDatRed, chDatGreen, cellMask, nucMask, paramInfo, returnDataPoints)
            if nargin < 5; paramInfo = []; end
            if nargin < 6; returnDataPoints = false; end

            if isempty(paramInfo)
                paramInfo = Coloc.genICParamsStruct();
            end

            cellCount = max(cellMask, [], 'all', 'omitnan');
            globalRes = Coloc.genICResultsStruct();
            cellRes(cellCount) = Coloc.genICResultsStruct();

            [paramInfo.chRed.climMin, paramInfo.chRed.climMax] = ImageUtils.autoPickRawContrastRange(chDatRed);
            [paramInfo.chGreen.climMin, paramInfo.chGreen.climMax] = ImageUtils.autoPickRawContrastRange(chDatGreen);

            %If stack is 3D and cell mask is flat, extend cell mask to 3D
            Z = size(chDatRed, 3);
            cZ = size(cellMask, 3);
            if cZ == 1
                cellMask = repmat(cellMask, [1 1 Z]);
            end
            clear cZ

            %Rescale channels to 0-1 (ignore contrast clipping initially)
            chdatRedRS = ImageUtils.linearRescaleTo01FullRange(chDatRed);
            chdatGreenRS = ImageUtils.linearRescaleTo01FullRange(chDatGreen);
            [gres, cres] = Coloc.coloc_internal_doICLMOnScaledData(chdatRedRS, chdatGreenRS, cellMask, nucMask, paramInfo, false, returnDataPoints);
            globalRes.lmRaw = gres;
            for c = 1:cellCount
                cellResSub = cellRes(c);
                cellResSub.lmRaw = cres(c);
                cellRes(c) = cellResSub;
            end
            clear gres cres cellResSub

            %Contrast clip
            chdatRedRS = ImageUtils.linearRescaleTo01ContrastRange(chDatRed, paramInfo.chRed.climMin, paramInfo.chRed.climMax);
            chdatGreenRS = ImageUtils.linearRescaleTo01ContrastRange(chDatGreen, paramInfo.chGreen.climMin, paramInfo.chGreen.climMax);
            [gres, cres] = Coloc.coloc_internal_doICLMOnScaledData(chdatRedRS, chdatGreenRS, cellMask, nucMask, paramInfo, true, returnDataPoints);
            globalRes.lmRawCLim = gres;
            for c = 1:cellCount
                cellResSub = cellRes(c);
                cellResSub.lmRawCLim = cres(c);
                cellRes(c) = cellResSub;
            end
            clear gres cres cellResSub

            %Apply smoothing filter and repeat
            chsm_r = RNAUtils.applySmoothFilter(chDatRed, paramInfo.localSmoothRad);
            chsm_g = RNAUtils.applySmoothFilter(chDatGreen, paramInfo.localSmoothRad);
            [paramInfo.chRed.smclimMin, paramInfo.chRed.smclimMax] = ImageUtils.autoPickRawContrastRange(chsm_r);
            [paramInfo.chGreen.smclimMin, paramInfo.chGreen.smclimMax] = ImageUtils.autoPickRawContrastRange(chsm_g);

            chdatRedRS = ImageUtils.linearRescaleTo01FullRange(chsm_r);
            chdatGreenRS = ImageUtils.linearRescaleTo01FullRange(chsm_g);
            [gres, cres] = Coloc.coloc_internal_doICLMOnScaledData(chdatRedRS, chdatGreenRS, cellMask, nucMask, paramInfo, false, returnDataPoints);
            globalRes.lmSmooth = gres;
            for c = 1:cellCount
                cellResSub = cellRes(c);
                cellResSub.lmSmooth = cres(c);
                cellRes(c) = cellResSub;
            end
            clear gres cres cellResSub

            chdatRedRS = ImageUtils.linearRescaleTo01ContrastRange(chsm_r, paramInfo.chRed.smclimMin, paramInfo.chRed.smclimMax);
            chdatGreenRS = ImageUtils.linearRescaleTo01ContrastRange(chsm_g, paramInfo.chGreen.smclimMin, paramInfo.chGreen.smclimMax);
            [gres, cres] = Coloc.coloc_internal_doICLMOnScaledData(chdatRedRS, chdatGreenRS, cellMask, nucMask, paramInfo, true, returnDataPoints);
            globalRes.lmSmoothCLim = gres;
            for c = 1:cellCount
                cellResSub = cellRes(c);
                cellResSub.lmSmoothCLim = cres(c);
                cellRes(c) = cellResSub;
            end
            clear gres cres cellResSub

            %Subtract re-smoothed image from raw, and repeat
            chsm_r = RNAUtils.applySmoothFilter(chDatRed, paramInfo.bkgSmoothRad);
            chsm_g = RNAUtils.applySmoothFilter(chDatGreen, paramInfo.bkgSmoothRad);
            chnbkg_r = double(chDatRed) - chsm_r;
            chnbkg_g = double(chDatGreen) - chsm_g;
            [paramInfo.chRed.nbkgclimMin, paramInfo.chRed.nbkgclimMax] = ImageUtils.autoPickRawContrastRange(chnbkg_r);
            [paramInfo.chGreen.nbkgclimMin, paramInfo.chGreen.nbkgclimMax] = ImageUtils.autoPickRawContrastRange(chnbkg_g);

            chdatRedRS = ImageUtils.linearRescaleTo01FullRange(chnbkg_r);
            chdatGreenRS = ImageUtils.linearRescaleTo01FullRange(chnbkg_g);
            [gres, cres] = Coloc.coloc_internal_doICLMOnScaledData(chdatRedRS, chdatGreenRS, cellMask, nucMask, paramInfo, false, returnDataPoints);
            globalRes.lmBkgSub = gres;
            for c = 1:cellCount
                cellResSub = cellRes(c);
                cellResSub.lmBkgSub = cres(c);
                cellRes(c) = cellResSub;
            end
            clear gres cres cellResSub
            
            chdatRedRS = ImageUtils.linearRescaleTo01ContrastRange(chnbkg_r, paramInfo.chRed.nbkgclimMin, paramInfo.chRed.nbkgclimMax);
            chdatGreenRS = ImageUtils.linearRescaleTo01ContrastRange(chnbkg_g, paramInfo.chGreen.nbkgclimMin, paramInfo.chGreen.nbkgclimMax);
            [gres, cres] = Coloc.coloc_internal_doICLMOnScaledData(chdatRedRS, chdatGreenRS, cellMask, nucMask, paramInfo, true, returnDataPoints);
            globalRes.lmBkgSubCLim = gres;
            for c = 1:cellCount
                cellResSub = cellRes(c);
                cellResSub.lmBkgSubCLim = cres(c);
                cellRes(c) = cellResSub;
            end
            clear gres cres cellResSub
        end
        
    end
end