%
%%
classdef ImageUtils

    methods(Static)

        %-------------------------------------- Image --------------------------------------

        %%
        function [cmin, cmax] = autoPickRawContrastRange(channelStackData)
            maxproj = double(max(channelStackData, [], 3, 'omitnan'));
            cmin = min(maxproj(:));
            cmax = median(maxproj(:)) + round(10 * std(maxproj(:)));
        end

        %%
        function [cmin, cmax] = autoPickFiltContrastRange(channelStackData)
            maxproj = double(max(channelStackData, [], 3, 'omitnan'));
            cmin = median(maxproj(:)) - round(0 * std(maxproj(:)));
            cmax = median(maxproj(:)) + round(10 * std(maxproj(:)));
        end

        %%
        function image8 = linearRescaleToU8FullRange(imageIn)
            %Basically, minimum (whatever it is) is set to 0, and maximum
            %to 255
            valMin = min(imageIn, [], 'all', 'omitnan');
            imageIn = imageIn - valMin; %Normalize min to 0
            valMax = max(imageIn, [], 'all', 'omitnan');
            imageIn = imageIn ./ valMax; %Normalize max to 1

            image8 = uint8(round(imageIn .* 255.0));
        end
        
        %%
        function image8 = linearRescaleU16ToU8(image16)
            image = double(image16) ./ double(0xffff);
            image8 = uint8(round(image .* 255.0));
        end

        %%
        function imageDbl = linearRescaleTo01FullRange(imageIn)
            imageIn = double(imageIn);
            if nnz(imageIn) > 0
                valMin = min(imageIn, [], 'all', 'omitnan');
                imageIn = imageIn - valMin; %Normalize min to 0
                valMax = max(imageIn, [], 'all', 'omitnan');
                imageDbl = imageIn ./ valMax; %Normalize max to 1
            else
                imageDbl = imageIn;
            end
        end

        %%
        function imageDbl = linearRescaleTo01ContrastRange(imageIn, cMin, cMax)
            imageIn = double(imageIn);
            if cMin == cMax
                X = size(imageIn, 2);
                Y = size(imageIn, 1);
                %Z = size(imageIn, 3);
                if cMax == 0
                    imageDbl = zeros(Y,X);
                else
                    imageDbl = ones(Y,X);
                end
            else
                imageIn = imageIn - cMin; %Normalize min to 0
                imageDbl = imageIn ./ cMax; %Normalize max to 1
            end
            %Clip.
            imageDbl(imageDbl < 0.0) = 0.0;
            imageDbl(imageDbl > 1.0) = 1.0;
        end

        %%
        function clutSet = loadUtilCLUTs()
            datPath = './utils/clut.mat';
            if isfile(datPath)
                load(datPath, 'clutSet');
            else
                clutSet = [];
            end
        end

        %-------------------------------------- Copy/Isolation --------------------------------------

        %%
        function [d_min, d_max, dtrim_lo, dtrim_hi, needs_trim] = getDimSpotIsolationParams(d_coord, max_d, rad)
            d_coord = int32(d_coord);
            max_d = int32(max_d);
            rad = int32(rad);
            
            d_min = d_coord - rad; d_max = d_coord + rad;
            dtrim_lo = max((1 - d_min), 0);
            dtrim_hi = max(d_max - max_d,0);
            d_min = max(d_min, 1);
            d_max = min(d_max, max_d);
            needs_trim = isscalar(d_coord) & (dtrim_lo > 0 | dtrim_hi > 0);
        end
        
        %%
        function spot_data = isolateSpotData2D(src_img, x, y, xrad, yrad)
            Y = size(src_img,1);
            X = size(src_img,2);
            
            [x_min, x_max, xtrim_lo, xtrim_hi, ~] = RNAUtils.getDimSpotIsolationParams(x, X, xrad);
            [y_min, y_max, ytrim_lo, ytrim_hi, ~] = RNAUtils.getDimSpotIsolationParams(y, Y, yrad);
            
            xdim = (xrad * 2) + 1;
            ydim = (yrad * 2) + 1;
            
            spot_data = zeros(ydim, xdim);
            spot_data(ytrim_lo+1:ydim-ytrim_hi, xtrim_lo+1:xdim-xtrim_hi) = ...
                src_img(y_min:y_max, x_min:x_max);
        end
        
        %%
        function spot_data = isolateSpotData(src_img, x, y, z, xyrad, zrad)
            Y = size(src_img,1);
            X = size(src_img,2);
            Z = size(src_img,3);
            
            [x_min, x_max, xtrim_lo, xtrim_hi, ~] = RNAUtils.getDimSpotIsolationParams(x, X, xyrad);
            [y_min, y_max, ytrim_lo, ytrim_hi, ~] = RNAUtils.getDimSpotIsolationParams(y, Y, xyrad);
            [z_min, z_max, ztrim_lo, ztrim_hi, ~] = RNAUtils.getDimSpotIsolationParams(z, Z, zrad);
            
            xydim = (xyrad * 2) + 1;
            zdim = (zrad * 2) + 1;
            
            spot_data = zeros(xydim, xydim, zdim);
            spot_data(ytrim_lo+1:xydim-ytrim_hi, xtrim_lo+1:xydim-xtrim_hi, ztrim_lo+1:zdim-ztrim_hi) = ...
                src_img(y_min:y_max, x_min:x_max, z_min:z_max);
        end

        %%
        function [tRange, sRange] = getCopyCoords(trgDat, srcDat, tCoord, sCoord)
            tRange = struct();
            sRange = struct();

            %Convert to double
            tCoord.x = double(tCoord.x);
            tCoord.y = double(tCoord.y);
            tCoord.z = double(tCoord.z);
            sCoord.x = double(sCoord.x);
            sCoord.y = double(sCoord.y);
            sCoord.z = double(sCoord.z);

            sRange.X = size(srcDat, 2);
            sRange.Y = size(srcDat, 1);
            sRange.Z = size(srcDat, 3);

            tRange.X = size(trgDat, 2);
            tRange.Y = size(trgDat, 1);
            tRange.Z = size(trgDat, 3);

            ofsX = (tCoord.x - sCoord.x);
            tRange.x0 = ofsX + 1; 
            tRange.x1 = ofsX + sRange.X;
            clear ofsX

            ofsY = (tCoord.y - sCoord.y);
            tRange.y0 = ofsY + 1; 
            tRange.y1 = ofsY + sRange.Y;
            clear ofsY

            ofsZ = (tCoord.z - sCoord.z);
            tRange.z0 = ofsZ + 1; 
            tRange.z1 = ofsZ + sRange.Z;
            clear ofsZ

            sRange.x0 = 1; sRange.x1 = sRange.X;
            sRange.y0 = 1; sRange.y1 = sRange.Y;
            sRange.z0 = 1; sRange.z1 = sRange.Z;

            if tRange.x0 < 1
                diff = 1 - tRange.x0;
                tRange.x0 = 1;
                sRange.x0 = sRange.x0 + diff;
            end

            if tRange.x1 > tRange.X
                diff = tRange.x1 - tRange.X;
                tRange.x1 = tRange.X;
                sRange.x1 = sRange.x1 - diff;
            end

            if tRange.y0 < 1
                diff = 1 - tRange.y0;
                tRange.y0 = 1;
                sRange.y0 = sRange.y0 + diff;
            end

            if tRange.y1 > tRange.Y
                diff = tRange.y1 - tRange.Y;
                tRange.y1 = tRange.Y;
                sRange.y1 = sRange.y1 - diff;
            end

            if tRange.z0 < 1
                diff = 1 - tRange.z0;
                tRange.z0 = 1;
                sRange.z0 = sRange.z0 + diff;
            end

            if tRange.z1 > tRange.Z
                diff = tRange.z1 - tRange.Z;
                tRange.z1 = tRange.Z;
                sRange.z1 = sRange.z1 - diff;
            end
        end

        %%
        function imageOut = copyDataInto(trgDat, srcDat, tCoord, sCoord)
            if nargin < 4; sCoord = []; end
           
            if isempty(sCoord)
                %Assumes top left
                sCoord = struct();
                sCoord.x = 1;
                sCoord.y = 1;
                sCoord.z = 1;
            end

            [tRange, sRange] = ImageUtils.getCopyCoords(trgDat, srcDat, tCoord, sCoord);

            srcArea = srcDat(sRange.y0:sRange.y1, sRange.x0:sRange.x1, sRange.z0:sRange.z1);
            imageOut = trgDat;
            imageOut(tRange.y0:tRange.y1, tRange.x0:tRange.x1, tRange.z0:tRange.z1) = ...
                srcArea;
        end

        %%
        function maskOut = orDataInto(trgMask, srcMask, tCoord, sCoord)
            if nargin < 4; sCoord = []; end

            if isempty(sCoord)
                %Assumes top left
                sCoord = struct();
                sCoord.x = 1;
                sCoord.y = 1;
                sCoord.z = 1;
            end

            [tRange, sRange] = ImageUtils.getCopyCoords(trgMask, srcMask, tCoord, sCoord);

            maskOut = trgMask;
            sArea = srcMask(sRange.y0:sRange.y1, sRange.x0:sRange.x1, sRange.z0:sRange.z1);
            tArea = trgMask(tRange.y0:tRange.y1, tRange.x0:tRange.x1, tRange.z0:tRange.z1);
            maskOut(tRange.y0:tRange.y1, tRange.x0:tRange.x1, tRange.z0:tRange.z1) = ...
                or(tArea, sArea);
        end

        %%
        function imageOut = addDataInto(trgDat, srcDat, tCoord, sCoord)
            if nargin < 4; sCoord = []; end

            if isempty(sCoord)
                %Assumes top left
                sCoord = struct();
                sCoord.x = 1;
                sCoord.y = 1;
                sCoord.z = 1;
            end

            [tRange, sRange] = ImageUtils.getCopyCoords(trgDat, srcDat, tCoord, sCoord);

            imageOut = trgDat;
            sArea = srcDat(sRange.y0:sRange.y1, sRange.x0:sRange.x1, sRange.z0:sRange.z1);
            tArea = trgDat(tRange.y0:tRange.y1, tRange.x0:tRange.x1, tRange.z0:tRange.z1);
            imageOut(tRange.y0:tRange.y1, tRange.x0:tRange.x1, tRange.z0:tRange.z1) = ...
                tArea + sArea;
        end

        %-------------------------------------- Render --------------------------------------

        %%
        function outputRGBDbl = alphaLayerOn01Image(baseRGBDbl, layerDbl, layerColor, layerMasterAlpha)
            %Base and output are all 3 channel (RGB) 2D images with
            %intensity range of 0.0 - 1.0
            %Layer is single channel
            outputRGBDbl = baseRGBDbl;

            layerR = (layerDbl .* layerMasterAlpha) .* (layerColor(1));
            layerG = (layerDbl .* layerMasterAlpha) .* (layerColor(2));
            layerB = (layerDbl .* layerMasterAlpha) .* (layerColor(3));

            baseWeightR = 1.0 - layerR;
            baseWeightG = 1.0 - layerG;
            baseWeightB = 1.0 - layerB;

            r = (baseRGBDbl(:,:,1) .* baseWeightR) + layerR;
            g = (baseRGBDbl(:,:,2) .* baseWeightG) + layerG;
            b = (baseRGBDbl(:,:,3) .* baseWeightB) + layerB;

            outputRGBDbl(:,:,1) = r;
            outputRGBDbl(:,:,2) = g;
            outputRGBDbl(:,:,3) = b;
        end

        %%
        function figHandle = drawSpotCircles(figHandle, callTable, threshold, z, color)
            %If z is 0, use MIP (and all z)
            callTable = callTable(callTable{:, 'dropout_thresh'} >= threshold, :);
            if z > 0
                callTable = callTable(callTable{:, 'isnap_z'} == z, :);
            end

            xx = callTable{:, 'isnap_x'};
            yy = callTable{:, 'isnap_y'};
           
            figure(figHandle);
            plot(xx, yy, 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 10, 'MarkerEdgeColor', color, 'MarkerFaceColor', 'none');
        end

    end
end