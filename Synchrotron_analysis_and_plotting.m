%% Pine cone analysis
% For data analysis conducted by the authors, the following columns were used. The scale (1 pixel = 0.65 microns) had been set on FIJI prior to image analysis. A different FIJI set-up may result in changes to the column number:
%   Col 2 : Area (cell lumen size)
%   Col 3 : X coordinate
%   Col 4 : Y coordinate 
%   Col 7 : Circularity
%   Col 9 : Slice number
clear;

%% ---- 1. Load Data -------------------------------------------------------
csvFile = ''; % %input csv file name % 

opts = detectImportOptions(csvFile);
opts.SelectedVariableNames = opts.VariableNames([2, 3, 4, 7, 9]); %if appropriate change column numbers here, based on FIJI output.
T = readtable(csvFile, opts);
T.Properties.VariableNames = {'Area', 'X', 'Y', 'Circularity', 'Slice'};

%% ---- 2. Group Slices into Bins of 10 ------------------------------------
T.Group = ceil(T.Slice / 10); %round slice number to nearest integer e.g. 3.1 goes to 4 therefore, group into groups of 10
groupIDs  = unique(T.Group);%no. of unique  groups- creates variable of 1,2,3....
numGroups = numel(groupIDs); % counts number of groups and returns value

% Count how many slices are actually in each group
slicesPerGroup = zeros(numGroups, 1);
for g = 1:numGroups
    slicesPerGroup(g) = numel(unique(T.Slice(T.Group == groupIDs(g)))); 
end

%% bin y coordinates
i=1;
j=10; %set group size to 10 microns
yMin_f  = min(T.Y); % find minmum y value- already scaled to microns
yMax_f  = max(T.Y); % find maximum y value - already scaled to microns
yRound2=ceil(yMax_f/10)*10; % rounds up to nearest 10 max y-value to allocate data to correct group
edges_f=i:j:yRound2; %creates evenly spaced groups of 10 microns 
yCentres_f = (edges_f(1:end-1) + edges_f(2:end)) / 2;
[~,n] = size(edges_f);
numYBins2=n-1;%find number of groups
%% ---------- 4. Data analysis---------------------------------
medianArea_f = NaN(numYBins2, numGroups);
medianCirc_f = NaN(numYBins2, numGroups);
CellLumenCountRaw_f = NaN(numYBins2, numGroups);
CellLumenCountNorm_f = NaN(numYBins2, numGroups);
CellLumenDensity_f = NaN(numYBins2, numGroups);
medianPerimeter_f = NaN(numYBins2, numGroups);

for g = 1:numGroups
    gID  = groupIDs(g);
    mask = T.Group == gID;
    yG   = T.Y(mask);
    aG   = T.Area(mask);
    cG   = T.Circularity(mask); 
    n_slices = slicesPerGroup(g);
    xG       = T.X(mask); 
    pG = sqrt((4*pi*aG) ./ cG); %calculate the perimeter using Equation 1 from the main body of the text

    for b = 1:numYBins2
        inBin = yG >= edges_f(b) & yG < edges_f(b+1); %determine if y data set falls within current bin
        nBin  = sum(inBin);          
        if nBin > 0
            medianArea_f(b, g)    = median(aG(inBin)); %if in bin, find median area
            medianCirc_f(b, g)    = median(cG(inBin)); %determine median circularity
            CellLumenCountRaw_f(b, g)  = nBin;              %count number of entries in bin
            CellLumenCountNorm_f(b, g) = nBin / n_slices; %normalise count by number of slices to account for bins with less slices- should only affect last bin
            medianPerimeter_f(b, g) = median(pG(inBin), 'omitnan');
            xRange           = max(xG(inBin)) - min(xG(inBin)); %find range in x values
            regionArea       = xRange * j;          % 10 µm bin height, and adjusted x bin size
            if regionArea > 0
                CellLumenDensity_f(b, g) = nBin / (regionArea*n_slices* 0.65); % calculate cell lumen cross-sectional area density, dividing number of cell lumens in bin by bin area * 0.65 um (slice position changed to reflect pixel size)
            end
        end
            
    end
 
end

%% ------------------ 5. Data plotting ----------------------
maxZ = 2000* 0.65; %max number of projections * 0.65 microns scale- converting z-stack position into microns
cmap = parula(256);% 
%manually set the background tissue regions e.g. strands, sclereid, brown tissue etc. by looking at the FIJI data. Setting the x and y position boundaries on the plot.
xStrands = [0 0 214 214]; %set x-coords of strands, brown tissue and sclereid based on fiji data, this is used for background colour plotting
xBrown = [214 214 414 414];
xSclereid = [414 414 1000 1000];
ay = [0 300 300 0];
by = [0 1 1 0];
cy = [0 0.012 0.012 0];
dy = [0 100 100 0];

threshold = 1000;
medianArea_f(medianArea_f > threshold) = NaN;
figure;
ax1=gca;
set(ax1, 'FontSize', 40);
hold on;
fill(xStrands,ay,[0.92, 0.96, 0.92])
fill(xBrown,ay,[0.98, 0.98, 0.95])
fill(xSclereid,ay,[0.92, 0.94, 0.96])
for g = 1:numGroups
    % Z position of this 10-um group
    z = (groupIDs(g) - 0.5) * 10 * 0.65;
    % Convert Z position to colour-map index
    colourIndex = round((z / maxZ) * (size(cmap,1)-1)) + 1;
    colourIndex = max(1, min(size(cmap,1), colourIndex));
    idx = yCentres_f >= 0;
    % Extract data
    y = medianArea_f(:,g);
    plot(yCentres_f(idx), y(idx), 'Color', cmap(colourIndex,:), 'LineWidth', 1.2);
end
hold off;
xlabel('Distance from adaxial epidermis / \mum', 'FontSize', 40);
ylabel('Cell Lumen Area / \mum^2', 'FontSize', 40);
ylim([0 300]);
xlim([0 1000])
colormap(ax1, cmap);
clim(ax1, [0 1300]); %1300 value based on max number of images in stack (2000) * 0.65microns scale size
cb = colorbar;
cb.Label.String = 'Depth along scale (z-axis) / \mum';
cb.FontSize = 40;
grid on;
box on;
lgd=legend('Strands','Brown tissue','Sclereid');
lgd.Title.String = 'Tissue Component Region';

figure
set(gca, 'FontSize', 40);
hold on;
fill(xStrands,by,[0.92, 0.96, 0.92])
fill(xBrown,by,[0.98, 0.98, 0.95])
fill(xSclereid,by,[0.92, 0.94, 0.96])
for g = 1:numGroups
    z = groupIDs(g);
    colourIndex = round(z) + 1;
    idx = yCentres_f >= 0;
    y = medianCirc_f(:,g);
    outliers = isoutlier(y, 'movmedian', 5);
    y(outliers) = NaN;
    plot(yCentres_f(idx), y(idx),  'Color', cmap(colourIndex,:), 'LineWidth', 1.2);
end
hold off;
xlabel('Distance from adaxial epidermis / \mum', 'FontSize', 40);
ylabel('Circularity', 'FontSize', 40);
ylim([0 1])
xlim([0 1000])
grid on;
box on;

threshold = 0.0005;
CellLumenDensity_f(CellLumenDensity_f < threshold) = NaN;
figure
set(gca, 'FontSize', 40);
hold on;
fill(xStrands,ay,[0.92, 0.96, 0.92])
fill(xBrown,ay,[0.98, 0.98, 0.95])
fill(xSclereid,ay,[0.92, 0.94, 0.96])
for g = 1:numGroups
    z = groupIDs(g);
    colourIndex = round(z) + 1;
    idx = yCentres_f >= 0;
    y = CellLumenDensity_f(:,g);
    outliers = isoutlier(y, 'movmedian', 5);
    y(outliers) = NaN;
    plot(yCentres_f(idx), y(idx), 'Color', cmap(colourIndex,:), 'LineWidth', 1.2);
end
hold off;
xlabel('Distance from adaxial epidermis / \mum', 'FontSize', 40);
ylabel('Cell lumen density / cells µm^{-3}', 'FontSize', 40);
ylim([0 0.0185])
xlim([0 1000])
grid on;
box on;

figure
set(ax1, 'FontSize', 40);
hold on;
fill(xStrands,dy,[0.92, 0.96, 0.92])
fill(xBrown,dy,[0.98, 0.98, 0.95])
fill(xSclereid,dy,[0.92, 0.94, 0.96])
for g = 1:numGroups
    z = groupIDs(g);
    colourIndex = round(z) + 1;
    idx = yCentres_f >= 0;
    y = medianPerimeter_f(:,g);
    outliers = isoutlier(y, 'movmedian', 5);
    y(outliers) = NaN;
    plot(yCentres_f(idx), y(idx),'Color', cmap(colourIndex,:), 'LineWidth', 1.2);
end
hold off;
xlabel('Distance from adaxial epidermis / \mum', 'FontSize', 40);
ylabel('Cell lumen perimeter / \mum', 'FontSize', 40);
xlim([0 1000]);
ylim([0 100])
grid on;
box on;
