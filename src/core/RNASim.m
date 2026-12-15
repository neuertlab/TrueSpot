%
%%

classdef RNASim

    properties (Constant)
        MASK_STRAT_APROP = 0;
        MASK_STRAT_RAD = 1;
    end
    
    methods (Static)

        %----------------------------- Structs -----------------------------

        %%
        function paramStruct = genSpotGroupGenParamStruct()
            paramStruct = struct();
            paramStruct.spotCount = 0;

            %Intensity of a single spot
            paramStruct.meanPeak = NaN;
            paramStruct.stdPeak = NaN;

            %Gaussian rads (All in pixels)
            %(FWHM)
            paramStruct.gwMeanX = NaN;
            paramStruct.gwMeanY = NaN;
            paramStruct.gwMeanZ = NaN;
            paramStruct.gwStdX = NaN;
            paramStruct.gwStdY = NaN;
            paramStruct.gwStdZ = NaN;

            %Multi-spot parameters
            paramStruct.brightnessThreshold = NaN;
            paramStruct.singleIntensity = NaN;

            paramStruct.brightStDevs = 2;
            paramStruct.globalBrightTh = NaN;
            paramStruct.globalSingleInt = NaN;

            %From SingleCell
            paramStruct.spotTable = table.empty();
            paramStruct.spotZFits = [];

            %Misc
            paramStruct.randomSeed = NaN;
            paramStruct.filterDups = false;
            paramStruct.zAdj = 1.0;

            paramStruct.simMaskStrat = RNASim.MASK_STRAT_APROP;
            paramStruct.simMaskCutoff = 0.5;
            paramStruct.simMaskISnap = true; %Snap center to integer coords
        end

        %----------------------------- Spot Image Gen -----------------------------

        %%
        function rad_mask = genRadiusMask(dims, center, rad, zxRatio)
            [XX,YY,ZZ] = meshgrid(1:1:dims.x,1:1:dims.y,1:1:dims.z);

            center.x = double(center.x);
            center.y = double(center.y);
            center.z = double(center.z);

            x_factor = (XX - center.x).^2;
            y_factor = (YY - center.y).^2;
            z_factor = ((ZZ - center.z) .* zxRatio) .^2;

            dist3 = sqrt(x_factor + y_factor + z_factor);
            rad_mask = (dist3 <= rad);
        end

        %%
        function gauss_spot = generateGaussian2D(xdim, ydim, mu_x, mu_y, w_x, w_y, peak)
            %For this function, mu parameters are ZERO-BASED
            [XX,YY] = meshgrid(1:1:xdim,1:1:ydim);
            
            x_factor = (XX - mu_x - 1).^2;
            y_factor = (YY - mu_y - 1).^2;
            xw_factor = 2 * (w_x^2);
            yw_factor = 2 * (w_y^2);
            
            gauss_spot = peak * exp(-((x_factor ./ xw_factor) + (y_factor ./ yw_factor)));
        end

        %%
        function gauss_spot = generateGaussian3D(xdim, ydim, zdim, mu_x, mu_y, mu_z, w_x, w_y, w_z, peak)
            %For this function, mu parameters are ZERO-BASED
            [XX,YY,ZZ] = meshgrid(1:1:xdim,1:1:ydim,1:1:zdim);
            
            x_factor = (XX - mu_x - 1).^2;
            y_factor = (YY - mu_y - 1).^2;
            z_factor = (ZZ - mu_z - 1).^2;
            xw_factor = 2 * (w_x^2);
            yw_factor = 2 * (w_y^2);
            zw_factor = 2 * (w_z^2);
            
            gauss_spot = peak * exp(-((x_factor ./ xw_factor) + (y_factor ./ yw_factor) + (z_factor ./ zw_factor)));
        end

        %%
        function imageOut = addSimSpotToImage(simSpot, imageIn, c_x, c_y, c_z, sCoord)
            if nargin < 6; sCoord = []; end
           
            sX = size(simSpot, 2);
            sY = size(simSpot, 1);
            sZ = size(simSpot, 3);

            if isempty(sCoord)
                %Assumes center
                sCoord = struct();
                sCoord.x = floor(sX ./ 2) + 1;
                sCoord.y = floor(sY ./ 2) + 1;
                sCoord.z = floor(sZ ./ 2) + 1;
            end

            iCoord = struct('x', c_x, 'y', c_y, 'z', c_z);
            imageOut = ImageUtils.addDataInto(imageIn, simSpot, iCoord, sCoord);
        end

        %%
        function maskOut = addSimMaskToImage(simMask, maskIn, c_x, c_y, c_z, sCoord)
            if nargin < 6; sCoord = []; end
           
            sX = size(simMask, 2);
            sY = size(simMask, 1);
            sZ = size(simMask, 3);

            if isempty(sCoord)
                %Assumes center
                sCoord = struct();
                sCoord.x = floor(sX ./ 2) + 1;
                sCoord.y = floor(sY ./ 2) + 1;
                sCoord.z = floor(sZ ./ 2) + 1;
            end

            iCoord = struct('x', c_x, 'y', c_y, 'z', c_z);
            maskOut = ImageUtils.orDataInto(maskIn, simMask, iCoord, sCoord);
        end

        %%
        function sim_spot_mask = maskSimSpot(sim_spot, strat, cutoffParam, center_local, zxRatio)
            if (strat == RNASim.MASK_STRAT_APROP)
                sim_spot_mask = (sim_spot >= (cutoffParam .* A));
            elseif (strat == RNASim.MASK_STRAT_RAD)
                dims = struct();
                dims.x = size(sim_spot, 2);
                dims.y = size(sim_spot, 1);
                dims.z = size(sim_spot, 3);
                sim_spot_mask = RNASim.genRadiusMask(dims, center_local, cutoffParam, zxRatio);
            else
                sim_spot_mask = false(size(sim_spot));
            end
        end

        %%
        function center_local = rnasim_internal_centerCell2Local(genSpotTable, row, sim_spot)
            
            X = size(sim_spot, 2);
            Y = size(sim_spot, 1);
            Z = size(sim_spot, 3);

            radx = floor((X - 1) ./ 2);
            rady = floor((Y - 1) ./ 2);
            radz = floor((Z - 1) ./ 2);

            corner = struct();
            corner.x = double(genSpotTable{row, 'xinit'}) - radx;
            corner.y = double(genSpotTable{row, 'yinit'}) - rady;
            corner.z = double(genSpotTable{row, 'zinit'}) - radz;

            center_local = struct();
            center_local.x = genSpotTable{row, 'center_x'} - corner.x + 1;
            center_local.y = genSpotTable{row, 'center_y'} - corner.y + 1;
            center_local.z = genSpotTable{row, 'center_z'} - corner.z + 1;
        end

        %%
        function [genSpotTable, simData, simMask] = rnasim_internal_renderSingleKnown(spotGenParams, spotTable, allSpotFits, i, spotPos, genSpotTable, simData, simMask)
            spotFits = allSpotFits{i};
            xy_rad = floor(spotTable{i, 'xFWHM'} .* 2);
            sim_spot = RNASpot.generateSimSpotFromFit_Table(spotTable, i, spotFits, xy_rad);

            c_x = spotTable{i, 'xinit'};
            c_y = spotTable{i, 'yinit'};
            c_z = spotTable{i, 'zinit'};
            simData = RNASim.addSimSpotToImage(sim_spot, simData, c_x, c_y, c_z);
            clear xy_rad

            genSpotTable{spotPos, 'xinit'} = c_x;
            genSpotTable{spotPos, 'yinit'} = c_y;
            genSpotTable{spotPos, 'zinit'} = c_z;
            genSpotTable{spotPos, 'xgw'} = spotTable{i, 'xgw'};
            genSpotTable{spotPos, 'ygw'} = spotTable{i, 'ygw'};

            %center_d is ideally subpixel - pull from fits.
            midfit = spotFits(3);
            genSpotTable{spotPos, 'center_x'} = midfit.mu1;
            genSpotTable{spotPos, 'center_y'} = midfit.mu2;
            if isnan(spotTable{i, 'zrel'}) | (spotTable{i, 'zrel'} < 1)
                genSpotTable{spotPos, 'center_z'} = single(genSpotTable{spotPos, 'zinit'});
            else
                genSpotTable{spotPos, 'center_z'} = spotTable{i, 'zrel'} - 3 + single(c_z);
            end

            %Get z falloff and fit amplitude
            %Just use a gaussian fit for now even though Poly4 is used
            %originally? Just because it's easier here.
            if RNAUtils.isTableVariable(spotTable, 'zamp')
                zamp = spotTable{i, 'zamp'};
                genSpotTable{spotPos, 'zgw'} = spotTable{i, 'zgw'};
                genSpotTable{spotPos, 'amplitude'} = spotTable{i, 'zamp'};
                if isnan(zamp)
                    genSpotTable{spotPos, 'amplitude'} = spotTable{i, 'fitMInt'};
                end
                clear zamp
            else
                %Trim z fits, if needed.
                Z = size(simData, 3);
                spotFits = RNASpot.trimFitStack(c_z, Z, spotFits);
                loczmu = double(spotTable{i, 'zrel'});
                if (c_z < 3)
                    loczmu = loczmu - (3 - double(c_z));
                end

                %try gaussian fit based on previous z fit
                [zgw, A] = RNASpot.zFitGauss(loczmu, spotFits);
                genSpotTable{spotPos, 'zgw'} = zgw;
                genSpotTable{spotPos, 'amplitude'} = A;

                if isnan(zgw)
                    %Fit failed. Just use table value for amp
                    genSpotTable{spotPos, 'amplitude'} = spotTable{i, 'fitMInt'};
                end
                clear Z A zgw
            end

            %SimMask
            center_local = RNASim.rnasim_internal_centerCell2Local(genSpotTable, spotPos, sim_spot);
            if spotGenParams.simMaskISnap
                center_local.x = RNAUtils.roundAndClamp(center_local.x, 1, size(sim_spot, 2));
                center_local.y = RNAUtils.roundAndClamp(center_local.y, 1, size(sim_spot, 1));
                center_local.z = RNAUtils.roundAndClamp(center_local.z, 1, size(sim_spot, 3));
            end
            sim_spot_mask = RNASim.maskSimSpot(sim_spot, ...
                spotGenParams.simMaskStrat, spotGenParams.simMaskCutoff, center_local, spotGenParams.zAdj);
            simMask = RNASim.addSimMaskToImage(sim_spot_mask, simMask, c_x, c_y, c_z);
        end

        %%
        function [genSpotTable, simData, simMask] = rnasim_internal_renderKnownMultiInit(spotGenParams, spotTable, allSpotFits, i, spotPos, genSpotTable, simData, simMask)
            A = normrnd(spotGenParams.meanPeak, spotGenParams.stdPeak, 1);
            xgw = normrnd(spotGenParams.gwMeanX, spotGenParams.gwStdX, 1);
            ygw = normrnd(spotGenParams.gwMeanY, spotGenParams.gwStdY, 1);
            zgw = ((xgw + ygw) ./ 2 )./ spotGenParams.zAdj;

            i_x = spotTable{i, 'xinit'};
            i_y = spotTable{i, 'yinit'};
            i_z = spotTable{i, 'zinit'};

            genSpotTable{spotPos, 'xinit'} = i_x;
            genSpotTable{spotPos, 'yinit'} = i_y;
            genSpotTable{spotPos, 'zinit'} = i_z;
            genSpotTable{spotPos, 'xgw'} = xgw;
            genSpotTable{spotPos, 'ygw'} = ygw;
            genSpotTable{spotPos, 'zgw'} = zgw;
            genSpotTable{spotPos, 'amplitude'} = A;

            %center_d is ideally subpixel - pull from fits.
            spotFits = allSpotFits{i};
            midfit = spotFits(3);
            genSpotTable{spotPos, 'center_x'} = midfit.mu1;
            genSpotTable{spotPos, 'center_y'} = midfit.mu2;
            genSpotTable{spotPos, 'center_z'} = spotTable{i, 'zrel'} - 3 + double(i_z);

            c_x = double(genSpotTable{spotPos, 'center_x'});
            c_y = double(genSpotTable{spotPos, 'center_y'});
            c_z = double(genSpotTable{spotPos, 'center_z'});

            xyrad = ceil(RNAUtils.gw2fwhm(xgw)) + 2;
            zrad = ceil(RNAUtils.gw2fwhm(zgw)) + 1;
            xydim = (xyrad .* 2) + 1;
            zdim = (zrad .* 2) + 1;

            %Mu parameters must be ZERO based
            mu_x = (c_x - double(i_x)) + xyrad;
            mu_y = (c_y - double(i_y)) + xyrad;
            mu_z = (c_z - double(i_z)) + zrad;
            sim_spot = RNASim.generateGaussian3D(xydim, xydim, zdim, mu_x, mu_y, mu_z, xgw, ygw, zgw, A);
            simData = RNASim.addSimSpotToImage(sim_spot, simData, i_x, i_y, i_z);

            %SimMask
            center_local = RNASim.rnasim_internal_centerCell2Local(genSpotTable, spotPos, sim_spot);
            if spotGenParams.simMaskISnap
                center_local.x = RNAUtils.roundAndClamp(center_local.x, 1, size(sim_spot, 2));
                center_local.y = RNAUtils.roundAndClamp(center_local.y, 1, size(sim_spot, 1));
                center_local.z = RNAUtils.roundAndClamp(center_local.z, 1, size(sim_spot, 3));
            end
            sim_spot_mask = RNASim.maskSimSpot(sim_spot, ...
                spotGenParams.simMaskStrat, spotGenParams.simMaskCutoff, center_local, spotGenParams.zAdj);
            simMask = RNASim.addSimMaskToImage(sim_spot_mask, simMask, i_x, i_y, i_z);
        end

        %%
        function [genSpotTable, simData, simMask] = rnasim_internal_genNewSpotAt(spotGenParams, center, spotPos, genSpotTable, simData, simMask)
            A = normrnd(spotGenParams.meanPeak, spotGenParams.stdPeak, 1);
            xgw = normrnd(spotGenParams.gwMeanX, spotGenParams.gwStdX, 1);
            ygw = normrnd(spotGenParams.gwMeanY, spotGenParams.gwStdY, 1);
            zgw = ((xgw + ygw) ./ 2 )./ spotGenParams.zAdj;

            i_x = round(center.x);
            i_y = round(center.y);
            i_z = round(center.z);

            genSpotTable{spotPos, 'xinit'} = i_x;
            genSpotTable{spotPos, 'yinit'} = i_y;
            genSpotTable{spotPos, 'zinit'} = i_z;
            genSpotTable{spotPos, 'xgw'} = xgw;
            genSpotTable{spotPos, 'ygw'} = ygw;
            genSpotTable{spotPos, 'zgw'} = zgw;
            genSpotTable{spotPos, 'amplitude'} = A;

            genSpotTable{spotPos, 'center_x'} = center.x;
            genSpotTable{spotPos, 'center_y'} = center.y;
            genSpotTable{spotPos, 'center_z'} = center.z;

            xyrad = ceil(RNAUtils.gw2fwhm(xgw)) + 2;
            zrad = ceil(RNAUtils.gw2fwhm(zgw)) + 1;
            xydim = (xyrad .* 2) + 1;
            zdim = (zrad .* 2) + 1;

            %Mu parameters must be ZERO based
            mu_x = (center.x - i_x) + xyrad;
            mu_y = (center.y - i_y) + xyrad;
            mu_z = (center.z - i_z) + zrad;
            sim_spot = RNASim.generateGaussian3D(xydim, xydim, zdim, mu_x, mu_y, mu_z, xgw, ygw, zgw, A);
            simData = RNASim.addSimSpotToImage(sim_spot, simData, i_x, i_y, i_z);

            %SimMask
            center_local = RNASim.rnasim_internal_centerCell2Local(genSpotTable, spotPos, sim_spot);
            if spotGenParams.simMaskISnap
                center_local.x = RNAUtils.roundAndClamp(center_local.x, 1, size(sim_spot, 2));
                center_local.y = RNAUtils.roundAndClamp(center_local.y, 1, size(sim_spot, 1));
                center_local.z = RNAUtils.roundAndClamp(center_local.z, 1, size(sim_spot, 3));
            end
            sim_spot_mask = RNASim.maskSimSpot(sim_spot, ...
                spotGenParams.simMaskStrat, spotGenParams.simMaskCutoff, center_local, spotGenParams.zAdj);
            simMask = RNASim.addSimMaskToImage(sim_spot_mask, simMask, i_x, i_y, i_z);
        end
        
        %%
        function [genSpotTable, simData, simMask] = rnasim_internal_genMultiSpot(spotGenParams, spotTable, allSpotFits, i, simData, simMask, rawData)
            if nargin < 7; rawData = []; end

            X = size(simData, 2);
            Y = size(simData, 1);
            Z = size(simData, 3);
            rdims = struct('x', X, 'y', Y, 'z', Z);

            varNames = {'xinit', 'yinit', 'zinit', 'center_x', 'center_y', 'center_z', 'xgw', 'ygw', 'zgw', 'amplitude'};
            varTypes = {'int32', 'int32', 'int32', 'single', 'single', 'single', 'single', 'single', 'single', 'single'};

            table_size = [spotGenParams.spotCount size(varNames,2)];
            genSpotTable = table('Size', table_size, 'VariableTypes', varTypes, 'VariableNames', varNames);
            spotPos = 1;
            remainingSpots = spotGenParams.spotCount;

            c_x = spotTable{i, 'xinit'};
            c_y = spotTable{i, 'yinit'};
            c_z = spotTable{i, 'zinit'};
            ctrStruct = struct('x', c_x, 'y', c_y, 'z', c_z);
            radMask = RNASim.genRadiusMask(rdims, ctrStruct, spotTable{i, 'xFWHM'} + 1, spotGenParams.zAdj);
            if ~isempty(rawData)
                pixPool = rawData;
                pixPool(~radMask) = 0;
            else
                pixPool = [];
            end

            %subSpotCount = ceil(sint ./ spotGenParams.singleIntensity);
            if ~isempty(pixPool)
                pixPool(c_y, c_x, c_z) = 0;
            end
            clear c_x c_y c_z

            %Do initial
            [genSpotTable, simData, simMask] = ...
                RNASim.rnasim_internal_renderKnownMultiInit(spotGenParams, spotTable, allSpotFits, i, spotPos, genSpotTable, simData, simMask);
            remainingSpots = remainingSpots - 1;
            spotPos = spotPos + 1;

            %Then do the rest, each time seeding near
            %brightest voxel left within the radius of
            %original init position (if data provided)
            %If none left, be random.
            while(remainingSpots > 0)
                if ~isempty(pixPool) & (nnz(pixPool) > 0)
                    [~, mxidx] = max(pixPool, [], 'all', 'omitnan');
                    %Convert back to 3d coords
                    [c_y, c_x, c_z] = ind2sub([Y X Z], mxidx);
                    clear mxidx

                    %Add subpixel jitter
                    r = rand(1, 3) - 0.5;
                    ctrStruct.x = c_x + r(1);
                    ctrStruct.y = c_y + r(2);
                    ctrStruct.z = c_z + (r(3) .* (1 ./ spotGenParams.zAdj));
                else
                    %Use the init spot as a probability for
                    %picking a new center
                    sig_x = genSpotTable{1, 'xgw'};
                    sig_y = genSpotTable{1, 'ygw'};
                    sig_z = genSpotTable{1, 'zgw'};

                    ctrStruct.x = normrnd(double(spotTable{i, 'xinit'}), sig_x, 1);
                    ctrStruct.y = normrnd(double(spotTable{i, 'yinit'}), sig_y, 1);
                    ctrStruct.z = normrnd(double(spotTable{i, 'zinit'}), sig_z, 1);

                    ctrStruct.x = RNAUtils.clamp(ctrStruct.x, 0.5, (X + 0.49));
                    ctrStruct.y = RNAUtils.clamp(ctrStruct.y, 0.5, (Y + 0.49));
                    ctrStruct.z = RNAUtils.clamp(ctrStruct.z, 0.5, (Z + 0.49));

                    c_x = RNAUtils.roundAndClamp(ctrStruct.x, 1, X);
                    c_y = RNAUtils.roundAndClamp(ctrStruct.y, 1, Y);
                    c_z = RNAUtils.roundAndClamp(ctrStruct.z, 1, Z);

                    clear sig_x sig_y sig_z
                end
                %Generate
                [genSpotTable, simData, simMask]...
                    = RNASim.rnasim_internal_genNewSpotAt(spotGenParams, ctrStruct, spotPos, genSpotTable, simData, simMask);

                %Adjust center to make sure it's clamped value
                genSpotTable{spotPos, 'xinit'} = c_x;
                genSpotTable{spotPos, 'yinit'} = c_y;
                genSpotTable{spotPos, 'zinit'} = c_z;

                %Mark as used
                if ~isempty(pixPool)
                    pixPool(c_y, c_x, c_z) = 0;
                end
                clear c_x c_y c_z

                spotPos = spotPos + 1;
                remainingSpots = remainingSpots - 1;
            end
        end

        %%
        function [spotGenParams, genSpotTable, simData, simMask] = simCellSpots(cellObj, intensityThreshold, spotGenParams)
            if nargin < 3; spotGenParams = []; end

            if isempty(cellObj)
                genSpotTable = table.empty();
                simData = [];
                simMask = [];
                return;
            end

            if isempty(spotGenParams)
                spotGenParams = RNASim.genSpotGroupGenParamStruct();
            end

            %Reset RNG
            if ~isnan(spotGenParams.randomSeed)
                rng(spotGenParams.randomSeed);
            else
                rng('default');
            end

            [X, Y, Z] = cellObj.getCellBoxDims();
            simData = zeros(Y,X,Z);
            simMask = false(Y,X,Z);
           % genSpotTable = table.empty();

            spotGenParams = cellObj.getCloudSpotSimParams(...
                spotGenParams.globalBrightTh, spotGenParams.globalSingleInt, ...
                spotGenParams.filterDups, intensityThreshold, spotGenParams);

            baseSpotCount = size(spotGenParams.spotTable, 1);
            estSpotCount = 0;
            for s = 1:baseSpotCount
                sint = spotGenParams.spotTable{s, 'TotFitInt'};
                if (sint > spotGenParams.brightnessThreshold)
                    subSpotCount = ceil(sint ./ spotGenParams.singleIntensity);
                    estSpotCount = estSpotCount + subSpotCount;
                else
                    estSpotCount = estSpotCount + 1;
                end
            end
            varNames = {'xinit', 'yinit', 'zinit', 'center_x', 'center_y', 'center_z', 'xgw', 'ygw', 'zgw', 'amplitude'};
            varTypes = {'int32', 'int32', 'int32', 'single', 'single', 'single', 'single', 'single', 'single', 'single'};

            table_size = [estSpotCount size(varNames,2)];
            genSpotTable = table('Size', table_size, 'VariableTypes', varTypes, 'VariableNames', varNames);
            spotPos = 1;
            for s = 1:baseSpotCount
                sint = spotGenParams.spotTable{s, 'TotFitInt'};
                if (sint > spotGenParams.brightnessThreshold)
                    %Split into multiple
                    subSpotCount = ceil(sint ./ spotGenParams.singleIntensity);
                    scTotal = spotGenParams.spotCount;
                    spotGenParams.spotCount = subSpotCount;
                    [subSpotTable, simData, simMask] = RNASim.rnasim_internal_genMultiSpot(...
                        spotGenParams, spotGenParams.spotTable, spotGenParams.spotZFits, s, simData, simMask, []);
                    spotGenParams.spotCount = scTotal;
                    spotEnd = spotPos + subSpotCount - 1;
                    genSpotTable(spotPos:spotEnd, :) = subSpotTable;
                    spotPos = spotPos + subSpotCount;
                    clear scTotal subSpotCount spotEnd
                else
                    %Render as single as-is
                    [genSpotTable, simData, simMask] = RNASim.rnasim_internal_renderSingleKnown( ...
                        spotGenParams, spotGenParams.spotTable, spotGenParams.spotZFits, s, spotPos, genSpotTable, simData, simMask);
                    spotPos = spotPos + 1;
                end
                clear sint
            end

            %Clouds
            if ~isempty(cellObj.clouds)
                cloudCount = size(cellObj.clouds, 2);
                for i = 1:cloudCount
                    myCloud = cellObj.clouds(i);
                    if (myCloud.dropout_thresh > 0) & (myCloud.dropout_thresh < intensityThreshold)
                        continue;
                    end

                    %Scale up cloud info to full cell box so coords are
                    %correct
                    cloudData = zeros(Y,X,Z);
                    cloudMask = false(Y,X,Z);
                    x0 = myCloud.cloud_box.left;
                    x1 = myCloud.cloud_box.right;
                    y0 = myCloud.cloud_box.top;
                    y1 = myCloud.cloud_box.bottom;
                    z0 = myCloud.cloud_box.z_bottom;
                    z1 = myCloud.cloud_box.z_top;
                    cloudData(y0:y1, x0:x1, z0:z1) = myCloud.cloud_data;
                    cloudMask(y0:y1, x0:x1, z0:z1) = myCloud.cloud_mask;

                    cloudSpotCount = ceil(myCloud.total_intensity ./ spotGenParams.singleIntensity);
                    spotGenParams.spotCount = cloudSpotCount;
                    [cloudSpotTable, simCloudData, simCloudMask] = RNASim.reconCloudSpots(cloudMask, cloudData, spotGenParams);
                    if ~isempty(cloudSpotTable)
                        genSpotTable = [genSpotTable; cloudSpotTable];
                        simData = simData + simCloudData;
                        simMask = or(simMask, simCloudMask);
                    end
                end
            end

            %!!!!!!!!!!!!!!!!! DEBUG !!!!!!!!!!!!!!!!!
            % simProj = max(simData, [], 3, 'omitnan');
            % figure(1); clf;
            % imshow(simProj, []);
            % 
            % [cmin, cmax] = ImageUtils.autoPickRawContrastRange(simData);
            % figure(2); clf;
            % imshow(simProj, [cmin cmax]);
            % 
            % maskProj = max(simMask, [], 3, 'omitnan');
            % figure(3); clf;
            % imshow(maskProj, []);
            % clear simProj maskProj
        end

        %----------------------------- Cloud reconstruction -----------------------------

        %%
        function diff = reconCloudSpots_internal_genDiffImage(simData, cloudData, cloudMask)
            cloudData(~cloudMask) = 0;
            simData(~cloudMask) = 0;
            diff_raw = cloudData - simData;
            diff = RNA_Threshold_Common.applyGaussianFilter(diff_raw, 5, 2, 2);
        end

        %%
        function [genSpotTable, simData, simMask] = reconCloudSpots(cloudMask, cloudData, spotGenParams)
            %cloudMask and cloudData must be same dims as cell image.
            %Otherwise, spot coords will be WRONG.
            genSpotTable = table.empty();
            if isempty(spotGenParams); return; end

            X = size(cloudMask, 2);
            Y = size(cloudMask, 1);
            Z = size(cloudMask, 3);
            %cdims = struct('x', X, 'y', Y, 'z', Z);

            %Reset RNG
            if ~isnan(spotGenParams.randomSeed)
                rng(spotGenParams.randomSeed);
            else
                rng('default');
            end

            %Prep output
            simData = zeros(Y,X,Z);
            simMask = false(Y,X,Z);

            varNames = {'xinit', 'yinit', 'zinit', 'center_x', 'center_y', 'center_z', 'xgw', 'ygw', 'zgw', 'amplitude'};
            varTypes = {'int32', 'int32', 'int32', 'single', 'single', 'single', 'single', 'single', 'single', 'single'};

            table_size = [spotGenParams.spotCount size(varNames,2)];
            genSpotTable = table('Size', table_size, 'VariableTypes', varTypes, 'VariableNames', varNames);

            remainingSpots = spotGenParams.spotCount;
            spotPos = 1;
            %Start with known spots
            if ~isempty(spotGenParams.spotTable)
                %Look for spots inside this cloud
                sx = spotGenParams.spotTable{:, 'xinit'};
                sy = spotGenParams.spotTable{:, 'yinit'};
                sz = spotGenParams.spotTable{:, 'zinit'};
                allSpotCount = size(spotGenParams.spotTable, 1);

                inCloud = false(1, allSpotCount);
                for j = 1:allSpotCount
                    inCloud(j) = cloudMask(sy(j), sx(j), sz(j));
                end
                clear j sx sy sz allSpotCount

                if nnz(inCloud) > 0
                    cloudSpots = spotGenParams.spotTable(inCloud, :);
                    cloudFits = spotGenParams.spotZFits(inCloud);
                    csCount = size(cloudSpots, 1);

                    for i = 1:csCount
                        %Determine how many sub-spots
                        sint = cloudSpots{i, 'TotFitInt'};
                        if (sint > spotGenParams.brightnessThreshold)
                            %Split into multiple
                            subSpotCount = ceil(sint ./ spotGenParams.singleIntensity);
                            scTotal = spotGenParams.spotCount;
                            spotGenParams.spotCount = subSpotCount;
                            [subSpotTable, simData, simMask] = RNASim.rnasim_internal_genMultiSpot(...
                                spotGenParams, cloudSpots, cloudFits, i, simData, simMask, cloudData);
                            spotGenParams.spotCount = scTotal;
                            spotEnd = spotPos + subSpotCount - 1;
                            genSpotTable(spotPos:spotEnd, :) = subSpotTable;
                            remainingSpots = remainingSpots - subSpotCount;
                            spotPos = spotPos + subSpotCount;
                            clear scTotal subSpotCount subSpotTable spotEnd
                        else
                            %Render as single as-is
                            [genSpotTable, simData, simMask] = RNASim.rnasim_internal_renderSingleKnown( ...
                                spotGenParams, cloudSpots, cloudFits, i, spotPos, genSpotTable, simData, simMask);

                            remainingSpots = remainingSpots - 1;
                            spotPos = spotPos + 1;
                        end
                        clear sint
                    end
                    clear csCount cloudSpots cloudFits i
                end
                clear inCloud
            end

            %Fill in cloud
            %Pick seed points by using the highest value in the smoothed difference between the sim image
            %and raw image within the cloud mask. 
            while (remainingSpots > 0)
                diff = RNASim.reconCloudSpots_internal_genDiffImage(simData, cloudData, cloudMask);

                [~, mxidx] = max(diff, [], 'all', 'omitnan');
                %Convert back to 3d coords
                [c_y, c_x, c_z] = ind2sub([Y X Z], mxidx);
                clear mxidx

                %Add subpixel jitter
                r = rand(1, 3) - 0.5;
                ctrStruct.x = c_x + r(1);
                ctrStruct.y = c_y + r(2);
                ctrStruct.z = c_z + (r(3) .* (1 ./ spotGenParams.zAdj));

                [genSpotTable, simData, simMask]...
                    = RNASim.rnasim_internal_genNewSpotAt(spotGenParams, ctrStruct, spotPos, genSpotTable, simData, simMask);

                spotPos = spotPos + 1;
                remainingSpots = remainingSpots - 1;
                
                clear diff
            end
        end

    end
end