%
%%

classdef Coloc
    
    methods (Static)

        %----------------------------- Puncta Methods -----------------------------

        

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
        end

        %%
        function resStruct = genICLMResultsStruct()
            resStruct = struct();
            resStruct.cyto = genLMResultsSetStruct();
            resStruct.nuc = genLMResultsSetStruct();

            %resStruct.bkgHistoX = [];
            %resStruct.bkgHistoY = [];
        end

        %%
        function resStruct = genICResultsStruct()
            resStruct = struct();
            resStruct.lmRaw = Coloc.genICLMResultsStruct();
            resStruct.lmRawCLim = Coloc.genICLMResultsStruct();
            resStruct.lmSmooth = Coloc.genICLMResultsStruct();
            resStruct.lmSmoothCLim = Coloc.genICLMResultsStruct();
        end

        %%
        function chStruct = genChannelParamsStruct()
            chStruct = struct();
            chStruct.channelId = 0;
            chStruct.climMin = NaN;
            chStruct.climMax = NaN;
            chStruct.smclimMin = NaN;
            chStruct.smclimMax = NaN;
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
            dd_sort = sort(rr);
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
            rv = redVoxels(keepBool);
            gv = greenVoxels(keepBool);
            linmdl = fitlm(rv, gv);
            lmres.noBkg = Coloc.coloc_internal_lmobj2resstruct(linmdl, lmres.noBkg);

            %Over 50% of max only
            rOkay = (redVoxels >= 0.5);
            gOkay = (greenVoxels >= 0.5);
            keepBool = and(rOkay, gOkay);
            rv = redVoxels(keepBool);
            gv = greenVoxels(keepBool);
            linmdl = fitlm(rv, gv);
            lmres.over50 = Coloc.coloc_internal_lmobj2resstruct(linmdl, lmres.over50);

            lmres.bkgRedCutoff = redBkg;
            lmres.bkgGreenCutoff = greenBkg;
        end

        %%
        function [globalRes, cellRes] = coloc_internal_doICLMOnScaledData(redDatScaled, greenDatScaled, cellMask, nucMask, paramInfo, cclip)
            if nargin < 6; cclip = false; end

            cellCount = max(cellMask, [], 'all', 'omitnan');
            globalRes = Coloc.genICLMResultsStruct();
            cellRes(cellCount) = Coloc.genICLMResultsStruct();

            %Calculate background
            bkgMask = (cellMask == 0);
            bkgRed = Coloc.coloc_internal_findBackground(redDatScaled, bkgMask, paramInfo);
            bkgGreen = Coloc.coloc_internal_findBackground(greenDatScaled, bkgMask, paramInfo);

            %Global
            cAnyMask = (cellMask ~= 0);
            ccMask = and(cAnyMask, ~nucMask);
            cnMask = and(cAnyMask, nucMask);
            rr = redDatScaled(ccMask)';
            gg = greenDatScaled(ccMask)';
            if cclip
                rr = rr(rr < 1.0); rr = rr(rr > 0.0);
                gg = gg(gg < 1.0); gg = gg(gg > 0.0);
            end
            globalRes.cyto = Coloc.coloc_internal_doLMFit(rr, gg, bkgRed, bkgGreen, globalRes.cyto);
            rr = redDatScaled(cnMask)';
            gg = greenDatScaled(cnMask)';
            if cclip
                rr = rr(rr < 1.0); rr = rr(rr > 0.0);
                gg = gg(gg < 1.0); gg = gg(gg > 0.0);
            end
            globalRes.nuc = Coloc.coloc_internal_doLMFit(rr, gg, bkgRed, bkgGreen, globalRes.nuc);

            %Per cell
            for c = 1:cellCount
                thisCellRes = cellRes(c);

                cMask = (cellMask == c);
                ccMask = and(cMask, ~nucMask);
                cnMask = and(cMask, nucMask);
                rr = redDatScaled(ccMask)';
                gg = greenDatScaled(ccMask)';
                if cclip
                    rr = rr(rr < 1.0); rr = rr(rr > 0.0);
                    gg = gg(gg < 1.0); gg = gg(gg > 0.0);
                end
                thisCellRes.cyto = Coloc.coloc_internal_doLMFit(rr, gg, bkgRed, bkgGreen, thisCellRes.cyto);
                rr = redDatScaled(cnMask)';
                gg = greenDatScaled(cnMask)';
                if cclip
                    rr = rr(rr < 1.0); rr = rr(rr > 0.0);
                    gg = gg(gg < 1.0); gg = gg(gg > 0.0);
                end
                thisCellRes.nuc = Coloc.coloc_internal_doLMFit(rr, gg, bkgRed, bkgGreen, thisCellRes.nuc);

                cellRes(c) = thisCellRes;
            end
        end

        %%
        function [paramInfo, globalRes, cellRes] = quantRawIntensityColoc(chDatRed, chDatGreen, cellMask, nucMask, paramInfo)
            if nargin < 5; paramInfo = []; end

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
            [gres, cres] = Coloc.coloc_internal_doICLMOnScaledData(chdatRedRS, chdatGreenRS, cellMask, nucMask, paramInfo);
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
            [gres, cres] = Coloc.coloc_internal_doICLMOnScaledData(chdatRedRS, chdatGreenRS, cellMask, nucMask, paramInfo, true);
            globalRes.lmRawCLim = gres;
            for c = 1:cellCount
                cellResSub = cellRes(c);
                cellResSub.lmRawCLim = cres(c);
                cellRes(c) = cellResSub;
            end
            clear gres cres cellResSub

            %Apply smoothing filter and repeat
            chnbkg_r = RNAUtils.applyLocalBackgroundFilter(chDatRed);
            chnbkg_g = RNAUtils.applyLocalBackgroundFilter(chDatGreen);
            [paramInfo.chRed.smclimMin, paramInfo.chRed.smclimMax] = ImageUtils.autoPickRawContrastRange(chnbkg_r);
            [paramInfo.chGreen.smclimMin, paramInfo.chGreen.smclimMax] = ImageUtils.autoPickRawContrastRange(chnbkg_g);

            chdatRedRS = ImageUtils.linearRescaleTo01FullRange(chnbkg_r);
            chdatGreenRS = ImageUtils.linearRescaleTo01FullRange(chnbkg_g);
            [gres, cres] = Coloc.coloc_internal_doICLMOnScaledData(chdatRedRS, chdatGreenRS, cellMask, nucMask, paramInfo);
            globalRes.lmSmooth = gres;
            for c = 1:cellCount
                cellResSub = cellRes(c);
                cellResSub.lmSmooth = cres(c);
                cellRes(c) = cellResSub;
            end
            clear gres cres cellResSub

            chdatRedRS = ImageUtils.linearRescaleTo01ContrastRange(chnbkg_r, paramInfo.chRed.smclimMin, paramInfo.chRed.smclimMax);
            chdatGreenRS = ImageUtils.linearRescaleTo01ContrastRange(chnbkg_g, paramInfo.chGreen.smclimMin, paramInfo.chGreen.smclimMax);
            [gres, cres] = Coloc.coloc_internal_doICLMOnScaledData(chdatRedRS, chdatGreenRS, cellMask, nucMask, paramInfo, true);
            globalRes.lmSmoothCLim = gres;
            for c = 1:cellCount
                cellResSub = cellRes(c);
                cellResSub.lmSmoothCLim = cres(c);
                cellRes(c) = cellResSub;
            end
            clear gres cres cellResSub
        end
        
    end
end