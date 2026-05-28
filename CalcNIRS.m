%% CalcNIRS - Calculates changes in HbO and HbR concentrations
% This function processes raw NIRS intensity data and converts it into 
% relative concentration changes using the modified Beer-Lambert Law.
function [dHbR, dHbO, fig] = CalcNIRS(dataFile, SDS, tissueType, plotChannelIdx, extinctionCoefficientsFile, DPFperTissueFile, relDPFfile)

%% Section 1: Set Default File Paths
if nargin < 5 || isempty(extinctionCoefficientsFile)
    extinctionCoefficientsFile = 'ExtinctionCoefficientsData.csv';
end
if nargin < 6 || isempty(DPFperTissueFile)
    DPFperTissueFile = 'DPFperTissue.txt';
end
if nargin < 7 || isempty(relDPFfile)
    relDPFfile = 'RelativeDPFCoefficients.csv';
end

%% Section 2: Input Parameter Validation
if ~isfile(dataFile)
    error('Error: Data file "%s" not found.', dataFile);
end

filesToCheck = {extinctionCoefficientsFile, DPFperTissueFile, relDPFfile};
for i = 1:length(filesToCheck)
    if ~isfile(filesToCheck{i})
        error('Error: Required file "%s" not found.', filesToCheck{i});
    end
end

data = load(dataFile);
% Using 'SD' as verified in your specific data files [1, 2]
if ~isfield(data, 'd') || ~isfield(data, 't') || ~isfield(data, 'SD')
    error('Error: Data file must contain "d", "t", and "SD" fields.');
end

%% Section 3: Load Coefficients and Parameters
extinctionTable = readtable(extinctionCoefficientsFile);
dpfTable = readtable(DPFperTissueFile, 'Delimiter', '\t');
relDpfTable = readtable(relDPFfile);

tissueIdx = find(strcmpi(dpfTable.Tissue, tissueType));
if isempty(tissueIdx)
    error('Error: Tissue type "%s" not found in DPF file.', tissueType);
end
baseDPF = dpfTable.DPF(tissueIdx);

% Extract wavelengths using the 'SD' field [2]
lambda1 = data.SD.Lambda(1);
lambda2 = data.SD.Lambda(2);

% FIXED: Using 'relDPFcoeff' and 'wavelength' as identified via VariableNames
relDPF1 = relDpfTable.relDPFcoeff(relDpfTable.wavelength == lambda1);
relDPF2 = relDpfTable.relDPFcoeff(relDpfTable.wavelength == lambda2);

% Using 'wavelength' in lowercase for extinction coefficients [3]
eHbO1 = extinctionTable.HbO2(extinctionTable.wavelength == lambda1);
eHbR1 = extinctionTable.HHb(extinctionTable.wavelength == lambda1);
eHbO2 = extinctionTable.HbO2(extinctionTable.wavelength == lambda2);
eHbR2 = extinctionTable.HHb(extinctionTable.wavelength == lambda2);

%% Section 4: Concentration Calculation (Modified Beer-Lambert Law)
t = data.t;
intensity = data.d;
numChannels = size(intensity, 2) / 2;

% OD = log10(I0/I) as recommended in the instructions [4, 5]
I1 = intensity(:, 1:numChannels);
I2 = intensity(:, numChannels+1:end);
OD1 = log10(repmat(I1(1,:), size(I1,1), 1) ./ I1);
OD2 = log10(repmat(I2(1,:), size(I2,1), 1) ./ I2);

% Calculate effective pathlength [6]
Leff1 = SDS * baseDPF * relDPF1;
Leff2 = SDS * baseDPF * relDPF2;

% Matrix inversion to solve for concentrations [7, 8]
A = [eHbO1*Leff1, eHbR1*Leff1; eHbO2*Leff2, eHbR2*Leff2];
invA = inv(A);

dHbO = zeros(size(OD1));
dHbR = zeros(size(OD1));

for ch = 1:numChannels
    concentrations = invA * [OD1(:, ch)'; OD2(:, ch)'];
    dHbO(:, ch) = concentrations(1, :)';
    dHbR(:, ch) = concentrations(2, :)';
end

%% Section 5: Plotting (Task 2)
fig = [];
if ~isempty(plotChannelIdx)
    fig = figure;
    numPlots = length(plotChannelIdx);
    
    for i = 1:numPlots
        ch = plotChannelIdx(i);
        subplot(numPlots, 1, i);
        
        % HbO in red, HbR in blue [9]
        plot(t, dHbO(:, ch), 'r', 'LineWidth', 1.5); hold on;
        plot(t, dHbR(:, ch), 'b', 'LineWidth', 1.5);
        
        title(['Channel ', num2str(ch)]);
        xlabel('Time [s]');
        ylabel('\Delta Conc. [\muM]');
        legend('\Delta HbO', '\Delta HbR');
        grid on;
    end
end

end