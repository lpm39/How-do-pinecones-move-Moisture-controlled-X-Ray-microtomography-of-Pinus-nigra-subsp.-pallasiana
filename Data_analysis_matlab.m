%% Pine cone analysis
% Data columns:
%   Col 2 : Area (pore size)
%   Col 3 : X coordinate
%   Col 4 : Y coordinate
%   Col 7 : Circularity
%   Col 9 : Slice number
clear;

%% ---- 1. Load Data -------------------------------------------------------
csvFile = 'Results_greater_5um_circ'; % %input pore file name % 

opts = detectImportOptions(csvFile);
opts.SelectedVariableNames = opts.VariableNames([2, 3, 4, 7, 9]);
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

%% ---- 3. Bin Y coordinate -----------------------------------------------
i= 1 ; %remove any background noise data in image before pine cone starts, i.e. all y values that are just background 
T_filt = T(T.Y > i, :);  % change 300 (filter out all y values below set threshold)
j=10; %set group size of 10 microns
yMin_f  = min(T_filt.Y); % find minmum y value
yMax_f  = max(T_filt.Y); % find maximum y value
yRound2=ceil(yMax_f/10)*10; % rounds up to nearest 10 max y value to allocate data to correct group
edges_f=i:j:yRound2; %creates evenly spaced groups of 10 microns 
yCentres_f = (edges_f(1:end-1) + edges_f(2:end)) / 2;
[~,n] = size(edges_f);
numYBins2=n-1;%find number of groups

%% ---------- 4. Data analysis---------------------------------
medianArea_f = NaN(numYBins2, numGroups);
medianCirc_f = NaN(numYBins2, numGroups);
poreCountRaw_f = NaN(numYBins2, numGroups);
poreCountNorm_f = NaN(numYBins2, numGroups);
poreDensity_f = NaN(numYBins2, numGroups);

for g = 1:numGroups
    gID  = groupIDs(g);
    mask = T_filt.Group == gID;
    yG   = T_filt.Y(mask);
    aG   = T_filt.Area(mask);
    cG   = T_filt.Circularity(mask); 
    n_slices = slicesPerGroup(g);
    xG       = T_filt.X(mask);    

    for b = 1:numYBins2
        inBin = yG >= edges_f(b) & yG < edges_f(b+1); %determine if y data set falls within current bin
        nBin  = sum(inBin);          
        if nBin > 0
            medianArea_f(b, g)    = median(aG(inBin)); %if in bin find median size
            medianCirc_f(b, g)    = median(cG(inBin)); %determine circularity
            poreCountRaw_f(b, g)  = nBin;              %count number of entries in bin
            poreCountNorm_f(b, g) = nBin / n_slices;   %normalise count by number of slices to account for bins with less slices- should only affect last bin
        end
    % Pore density: pores per unit area of the rectangular region
            xRange           = max(xG(inBin)) - min(xG(inBin)); %find range in x values
            regionArea       = xRange * j;          % 10 µm bin height
            if regionArea > 0
                poreDensity_f(b, g) = nBin / (regionArea*n_slices); % calculate pore density, dividing number of pores in bin by bin area
            end
    end
 
end

% Error analysis Standard deviation across Y-bins for each slice group

stdCirc = std(medianCirc_f, 0, 1, 'omitnan'); %calculate std in circularity
stdArea = std(medianArea_f, 0, 1, 'omitnan'); %calculate std in area
stdDensity = std(poreDensity_f, 0, 1, 'omitnan'); %calculate std in pore density

% Results compilling
results = table(groupIDs(:), stdCirc(:), stdArea(:), stdDensity(:), 'VariableNames', {'SliceGroup','StdCircularity', 'StdPoreArea', 'StdPoreDensity'}); % combile results into a single table

%% ------------------ 5. Data plotting ----------------------
cmap = parula(130.1);% redefine after colormap() cleared it- makes colour ap

%manually set the background tissue regions e.g. sclerenchyma, sclereid
%etc. by looking at the ImageJ data
aax = [0 0 800 800];
bx = [800 800 1100 1100];
cx = [1100 1100 1400 1400];
ay = [0 300 300 0];
by = [0 1 1 0];
cy = [0 0.012 0.012 0];

figure;
ax = gca;
set(ax, 'FontSize', 30);
hold on;
fill(aax,ay,[0.92, 0.96, 0.92])
fill(bx,ay,[0.98, 0.98, 0.95])
fill(cx,ay,[0.92, 0.94, 0.96])
for g = 1:numGroups
    % Z position of this 10-um group
    z = groupIDs(g);
     % Convert Z position to colour-map index
    colourIndex = round(z) + 1;
    plot(yCentres_f, medianArea_f(:,g),  'Color', cmap(colourIndex,:), 'LineWidth', 1.2);
end
hold off;
xlabel('Y Position from tip / \mum', 'FontSize', 35);
ylabel('Median Pore Area / \mum^2', 'FontSize', 35);
ylim([0 300]);
xlim([0 1400])
% FIXED colour scale for all figures
 colormap(ax, cmap);
 clim(ax, [0 1300]);
 cb = colorbar;
 cb.Label.String = 'Depth from surface (z-axis) / \mum';
 cb.FontSize = 15;
grid on;
box on;
lgd=legend('Brown tissue','Sclerenchyma','Sclereid');
lgd.Title.String = 'Tissue Component Region';

figure
set(gca, 'FontSize', 30);
hold on;
fill(aax,by,[0.92, 0.96, 0.92])
fill(bx,by,[0.98, 0.98, 0.95])
fill(cx,by,[0.92, 0.94, 0.96])
for g = 1:numGroups
    % Z position of this 10-um group
    z = groupIDs(g);
     % Convert Z position to colour-map index
    colourIndex = round(z) + 1;
    plot(yCentres_f, medianCirc_f(:, g),  'Color', cmap(colourIndex,:), 'LineWidth', 1.2);
end
hold off;
xlabel('Y Position from tip / \mum', 'FontSize', 35);
ylabel('Circularity', 'FontSize', 35);
ylim([0 1])
xlim([0 1400])
grid on;
box on;
ax=[0 0 800 800];
ay=[0 0.012 0.012 0];
bx=[800 800 1100 1100];
cx=[1100 1100 1400 1400];

figure
set(gca, 'FontSize', 30);
hold on;
fill(ax,ay,[0.92, 0.96, 0.92])
fill(bx,ay,[0.98, 0.98, 0.95])
fill(cx,ay,[0.92, 0.94, 0.96])
for g = 1:numGroups
    % Z position of this 10-um group
    z = groupIDs(g);
     % Convert Z position to colour-map index
    colourIndex = round(z) + 1;
    plot(yCentres_f, poreDensity_f(:,g),  'Color', cmap(colourIndex,:), 'LineWidth', 1.2);
end
hold off;
xlabel('Y Position from tip / \mum', 'FontSize', 35);
ylabel('Pore Density / pores µm^{-2}', 'FontSize', 35);
ylim([0 0.012])
xlim([0 1400])
% FIXED colour scale for all figures
% colormap(ax, cmap);
% clim(ax, [0 1860]);
% cb = colorbar;
% cb.Label.String = 'Z Position / \mum';
% cb.FontSize = 15;
grid on;
box on;
