% =========================================================================
%  Hyperspectral Leaf Disease Detection (synthetic data, methods sandbox)
% -------------------------------------------------------------------------
%  Generates synthetic healthy/diseased leaf imagery, simulates a 30-band
%  hyperspectral cube (400-700 nm + a NIR-proxy band), and detects disease
%  using three spectral methods:
%     1. Spectral Angle Mapper (SAM) with statistical thresholding
%     2. Euclidean distance to a reference healthy spectrum
%     3. Combined SAM + Euclidean score with morphological spatial filtering
%  Validation against a ground-truth disease map: precision / recall / F1 /
%  accuracy, confusion matrix, and ROC/AUC. An optional section explores
%  NDVI / RENDVI / GNDVI for early-disease recall.
%
%  Requirements: MATLAB + Image Processing Toolbox (strel/imopen/imclose).
% =========================================================================

clc; clear; close all;
% working on optional ndvi stuff in the code, but will not be presenting it
% as it's still incomplete

%% Make RGB Leaf Images
H = 300; W = 200;
[X, Y] = meshgrid(linspace(-1,1,W), linspace(-1,1,H));

% Leaf shape
leafMask = ((X/0.6).^2 + (Y/0.9).^2) <= 1;

% Veins
midrib = exp(-(X.^2)/(2*0.005)) .* leafMask;
veins = zeros(H,W);
for k = -0.6:0.15:0.6
    veins = veins + exp(-((Y - k*X).^2)/(2*0.002)) .* leafMask;
end
veins = veins / max(veins(:));

% Base healthy color
R0 = 0.2; G0 = 0.6; B0 = 0.2;

% Texture
texture = 0.05 * randn(H,W);

% Healthy leaf
R_h = R0 + 0.15*midrib + 0.1*veins + texture;
G_h = G0 + 0.25*midrib + 0.2*veins + texture;
B_h = B0 + 0.10*midrib + 0.05*veins + texture;
R_h(~leafMask) = 1;
G_h(~leafMask) = 1;
B_h(~leafMask) = 1;
RGB_healthy = cat(3, R_h, G_h, B_h);
RGB_healthy = min(max(RGB_healthy,0),1);

% Diseased leaf
R_d = R_h; G_d = G_h; B_d = B_h;
rng(42); % For reproducible results

% Define multiple disease spots with different characteristics
spotCenters = [ 0.1, -0.3;   % [x, y] coordinates
               -0.3,  0.2;
                0.4,  0.1;
               -0.1, -0.1;
                0.2,  0.4];
spotSizes       = [0.15, 0.12, 0.08, 0.06, 0.10]; % Base radii
spotIntensities = [0.90, 0.70, 0.80, 0.50, 0.60]; % Disease severity (0-1)

% Initialize disease masks
diseaseCore    = zeros(H, W); % Core brown spots
diseaseHalo    = zeros(H, W); % Yellowing around spots
diseaseTexture = zeros(H, W); % Internal texture variation

for i = 1:size(spotCenters, 1)
    cx = spotCenters(i, 1);
    cy = spotCenters(i, 2);
    baseRadius = spotSizes(i);
    intensity  = spotIntensities(i);

    % Create irregular spot shape using direct angular perturbation
    angleField = atan2(Y - cy, X - cx);

    % Create radius variation directly from angle field
    radiusVariation = 1 + 0.3*sin(5*angleField) + 0.2*sin(8*angleField) + ...
        0.1*cos(3*angleField) + 0.15*sin(12*angleField);
    radiusVariation = max(radiusVariation, 0.4); % Prevent negative radii

    % Distance field for this spot
    distField = sqrt((X - cx).^2 + (Y - cy).^2);

    % Apply radius variation directly
    adaptiveRadius = baseRadius * radiusVariation;

    % Core disease spot with smooth transition
    coreDistance = distField ./ adaptiveRadius;
    coreMask = exp(-((coreDistance).^4) * 3); % Smooth falloff
    coreMask(coreDistance > 1.2) = 0;

    % Halo of early disease (yellowing) around core
    haloDistance = distField ./ (adaptiveRadius * 1.8);
    haloMask = exp(-((haloDistance).^2) * 2);
    haloMask(haloDistance > 1.5) = 0;
    haloMask = haloMask - coreMask; % Remove overlap with core
    haloMask(haloMask < 0) = 0;

    % Texture variation within spots
    localTexture = 0.3 * sin(10*X) .* sin(8*Y) + 0.2 * randn(H, W);
    textureMask = coreMask .* localTexture;

    % Accumulate disease effects with intensity scaling
    diseaseCore    = diseaseCore    + intensity * coreMask;
    diseaseHalo    = diseaseHalo    + intensity * 0.6 * haloMask;
    diseaseTexture = diseaseTexture + intensity * 0.3 * textureMask;
end

% Normalize and apply disease effects
diseaseCore    = min(diseaseCore, 1);
diseaseHalo    = min(diseaseHalo, 1);
diseaseTexture = min(max(diseaseTexture, -0.2), 0.2);

% Apply disease coloration: subtle visual changes but strong spectral signatures
% Core spots: barely visible to naked eye but spectrally distinct
healthyR = R_d; healthyG = G_d; healthyB = B_d;

% Subtle visual changes
brownR = healthyR + 0.092 + 0.051*diseaseTexture; % Barely noticeable red increase
brownG = healthyG - 0.050 + 0.031*diseaseTexture; % Minimal green reduction
brownB = healthyB - 0.031 + 0.025*diseaseTexture; % Tiny blue reduction

% Very subtle yellowing (chlorosis) colors - nearly invisible to naked eye
yellowR = healthyR + 0.050; % Almost no red increase
yellowG = healthyG - 0.035; % Minimal green reduction
yellowB = healthyB - 0.025; % Minimal blue reduction

% Blend colors based on disease intensity
R_d = healthyR.*(1-diseaseCore-diseaseHalo) + brownR.*diseaseCore + yellowR.*diseaseHalo;
G_d = healthyG.*(1-diseaseCore-diseaseHalo) + brownG.*diseaseCore + yellowG.*diseaseHalo;
B_d = healthyB.*(1-diseaseCore-diseaseHalo) + brownB.*diseaseCore + yellowB.*diseaseHalo;

% Ensure colors stay within valid range
RGB_diseased = cat(3, R_d, G_d, B_d);
RGB_diseased = min(max(RGB_diseased, 0), 1);

% Display RGB Images
figure('Position', [100, 100, 1000, 400]);
subplot(1,2,1); imshow(RGB_healthy);  title('Healthy Leaf (RGB)', 'FontSize', 14);
subplot(1,2,2); imshow(RGB_diseased); title('Diseased Leaf (RGB)', 'FontSize', 14);

% Disease severity visualization
figure('Position', [100, 600, 800, 300]);
subplot(1,2,1); imagesc(diseaseCore); axis image off; colorbar;
colormap(gca, hot);    title('Disease Core Intensity', 'FontSize', 12);
subplot(1,2,2); imagesc(diseaseHalo); axis image off; colorbar;
colormap(gca, autumn); title('Disease Halo (Chlorosis)', 'FontSize', 12);

%% Convert RGB to hyperspectral data
N = 30; % number of spectral bands
wavelengths = linspace(400,700,N);
Xh = zeros(H,W,N);
Xd = zeros(H,W,N);

% Spectral model with strong disease signatures but subtle visual changes
for k = 1:N
    lambda = wavelengths(k);

    % Realistic vegetation spectral response
    if lambda < 500 % Blue region - low reflectance (chlorophyll absorption)
        weight_r = 0.1; weight_g = 0.2; weight_b = 0.7;
        base_reflectance = 0.05;
    elseif lambda < 600 % Green region - higher reflectance
        weight_r = 0.1; weight_g = 0.8; weight_b = 0.1;
        base_reflectance = 0.10;
    elseif lambda < 700 % Red region - low reflectance (chlorophyll absorption)
        weight_r = 0.8; weight_g = 0.2; weight_b = 0.0;
        base_reflectance = 0.05;
    else % NIR region (simulated beyond 700 nm) - high reflectance
        weight_r = 0.4; weight_g = 0.4; weight_b = 0.2;
        base_reflectance = 0.50;
    end

    % Base healthy reflectance
    Xh(:,:,k) = base_reflectance + ...
        weight_r*RGB_healthy(:,:,1) + ...
        weight_g*RGB_healthy(:,:,2) + ...
        weight_b*RGB_healthy(:,:,3);

    % Diseased leaf with strong spectral signatures
    disease_factor = ones(size(diseaseCore));
    if lambda < 450        % Blue - minimal change
        disease_factor = 1 - 0.1*diseaseCore;
    elseif lambda < 550    % Green - moderate reduction (chlorophyll loss)
        disease_factor = 1 - 0.3*diseaseCore;
    elseif lambda < 680    % Red - less absorption (chlorophyll loss)
        disease_factor = 1 + 0.2*diseaseCore;
    elseif lambda < 750    % Red edge - dramatic change (key diagnostic region)
        disease_factor = 1 - 0.6*diseaseCore;
    else                   % NIR - significant reduction (cell structure damage)
        disease_factor = 1 - 0.5*diseaseCore;
    end

    % Chlorophyll-specific changes in diseased areas
    if lambda > 650 && lambda < 680 % Chlorophyll absorption region
        chlorophyll_effect = 1 + 0.4*diseaseCore; % Reduced absorption -> higher reflectance
    else
        chlorophyll_effect = 1;
    end
    disease_factor = disease_factor .* chlorophyll_effect;

    % Apply disease effects to base healthy spectrum
    base_diseased = base_reflectance + ...
        weight_r*RGB_diseased(:,:,1) + ...
        weight_g*RGB_diseased(:,:,2) + ...
        weight_b*RGB_diseased(:,:,3);
    Xd(:,:,k) = base_diseased .* disease_factor;

    % Keep reflectance in valid range (0-1)
    Xh(:,:,k) = min(max(Xh(:,:,k), 0), 1);
    Xd(:,:,k) = min(max(Xd(:,:,k), 0), 1);
end

% Add sensor noise
noise_level = 0.02;
Xh = Xh + noise_level * randn(size(Xh));
Xd = Xd + noise_level * randn(size(Xd));
Xh = min(max(Xh, 0), 1);
Xd = min(max(Xd, 0), 1);

%% Matrix-based spectral analysis
% Reshape cubes into pixel x band matrices
Dh = reshape(Xh, H*W, N);
Dd = reshape(Xd, H*W, N);

% Normalize spectra (unit length); epsilon prevents divide-by-zero
Dh = Dh ./ (vecnorm(Dh,2,2) + 1e-8);
Dd = Dd ./ (vecnorm(Dd,2,2) + 1e-8);

% Reference spectrum (mean healthy)
s_ref = mean(Dh(leafMask(:),:),1);
s_ref = s_ref / norm(s_ref);

% Spectral Angle Mapper (clamp argument to avoid numerical errors in acos)
angle_h = acos(max(min(Dh * s_ref', 1), -1));
angle_d = acos(max(min(Dd * s_ref', 1), -1));
angleImg_h = reshape(angle_h, H, W);
angleImg_d = reshape(angle_d, H, W);

% Visualize disease likelihood
figure('Position', [100, 300, 1200, 500]);
subplot(2,3,1); imshow(RGB_healthy);  title('Healthy Leaf (RGB)', 'FontSize', 12);
subplot(2,3,2); imshow(RGB_diseased); title('Diseased Leaf (RGB)', 'FontSize', 12);
subplot(2,3,3);
diseaseGroundTruth = diseaseCore + 0.5*diseaseHalo;
imagesc(diseaseGroundTruth); axis image off; colorbar; colormap(gca, hot);
title('Ground Truth Disease Map', 'FontSize', 12);
subplot(2,3,4); imagesc(angleImg_h); axis image off; colorbar;
title('Healthy: Spectral Angle', 'FontSize', 12);
subplot(2,3,5); imagesc(angleImg_d); axis image off; colorbar;
title('Diseased: Spectral Angle', 'FontSize', 12);
subplot(2,3,6);
diseaseDetection = angleImg_d; diseaseDetection(~leafMask) = 0;
imagesc(diseaseDetection); axis image off; colorbar;
title('Disease Detection Result', 'FontSize', 12);

%% Vegetation indices (optional analysis section)
findWavelength = @(target) find(abs(wavelengths - target) == min(abs(wavelengths - target)), 1);
red_idx     = findWavelength(650);  % Closest to red
nir_idx     = length(wavelengths);  % Highest available wavelength as NIR proxy
green_idx   = findWavelength(550);  % Green
rededge_idx = findWavelength(680);  % Red edge

NDVI_h   = (Xh(:,:,nir_idx) - Xh(:,:,red_idx))     ./ (Xh(:,:,nir_idx) + Xh(:,:,red_idx)     + eps);
NDVI_d   = (Xd(:,:,nir_idx) - Xd(:,:,red_idx))     ./ (Xd(:,:,nir_idx) + Xd(:,:,red_idx)     + eps);
RENDVI_h = (Xh(:,:,nir_idx) - Xh(:,:,rededge_idx)) ./ (Xh(:,:,nir_idx) + Xh(:,:,rededge_idx) + eps);
RENDVI_d = (Xd(:,:,nir_idx) - Xd(:,:,rededge_idx)) ./ (Xd(:,:,nir_idx) + Xd(:,:,rededge_idx) + eps);
GNDVI_h  = (Xh(:,:,nir_idx) - Xh(:,:,green_idx))   ./ (Xh(:,:,nir_idx) + Xh(:,:,green_idx)   + eps);
GNDVI_d  = (Xd(:,:,nir_idx) - Xd(:,:,green_idx))   ./ (Xd(:,:,nir_idx) + Xd(:,:,green_idx)   + eps);

NDVI_h(~leafMask)=0;   NDVI_d(~leafMask)=0;
RENDVI_h(~leafMask)=0; RENDVI_d(~leafMask)=0;
GNDVI_h(~leafMask)=0;  GNDVI_d(~leafMask)=0;

healthy_ndvi   = NDVI_h(leafMask);
healthy_rendvi = RENDVI_h(leafMask);
healthy_gndvi  = GNDVI_h(leafMask);

threshold_NDVI   = mean(healthy_ndvi)   - 2*std(healthy_ndvi);
threshold_RENDVI = mean(healthy_rendvi) - 2*std(healthy_rendvi);
threshold_GNDVI  = mean(healthy_gndvi)  - 2*std(healthy_gndvi);

diseaseMask_NDVI   = (NDVI_d   < threshold_NDVI)   & leafMask;
diseaseMask_RENDVI = (RENDVI_d < threshold_RENDVI) & leafMask;
diseaseMask_GNDVI  = (GNDVI_d  < threshold_GNDVI)  & leafMask;

figure('Position', [100, 100, 1200, 600]);
subplot(2,3,1); imagesc(NDVI_h);   axis image off; colorbar; title('Healthy NDVI');
subplot(2,3,2); imagesc(RENDVI_h); axis image off; colorbar; title('Healthy RENDVI');
subplot(2,3,3); imagesc(GNDVI_h);  axis image off; colorbar; title('Healthy GNDVI');
subplot(2,3,4); imagesc(NDVI_d);   axis image off; colorbar; title('Diseased NDVI');
subplot(2,3,5); imagesc(RENDVI_d); axis image off; colorbar; title('Diseased RENDVI');
subplot(2,3,6); imagesc(GNDVI_d);  axis image off; colorbar; title('Diseased GNDVI');

%% Method 1: SAM with statistical thresholding
healthy_sam = angleImg_h(leafMask);
mu_sam    = mean(healthy_sam);
sigma_sam = std(healthy_sam);
threshold_SAM = mu_sam + 3*sigma_sam;
diseaseMask_SAM = (angleImg_d > threshold_SAM) & leafMask;

%% Method 2: Euclidean distance classifier
dist_d = vecnorm(Dd - s_ref, 2, 2);
dist_h = vecnorm(Dh - s_ref, 2, 2);
distImg_d = reshape(dist_d, H, W);
distImg_h = reshape(dist_h, H, W);

healthy_euc = distImg_h(leafMask);
mu_euc    = mean(healthy_euc);
sigma_euc = std(healthy_euc);
threshold_EUC = mu_euc + 3*sigma_euc;
diseaseMask_EUC = (distImg_d > threshold_EUC) & leafMask;

%% Method 3: Combined detection with spatial filtering
sam_norm = (angleImg_d - min(angleImg_d(:))) / (max(angleImg_d(:)) - min(angleImg_d(:)) + eps);
euc_norm = (distImg_d  - min(distImg_d(:)))  / (max(distImg_d(:))  - min(distImg_d(:))  + eps);
combined = 0.5 * sam_norm + 0.5 * euc_norm;

healthy_comb = combined(leafMask);
threshold_COMB = mean(healthy_comb) + 1.2 * std(healthy_comb);
diseaseMask_COMB = (combined > threshold_COMB) & leafMask;

se_open  = strel('disk', 1);
se_close = strel('disk', 1);
diseaseMask_COMB = imopen(diseaseMask_COMB, se_open);
diseaseMask_COMB = imclose(diseaseMask_COMB, se_close);

%% Evaluation
GT = logical((diseaseGroundTruth > 0.3) & leafMask);
y_true = GT(:);

earlyMask   = (diseaseHalo > 0.15) & (diseaseCore < 0.10) & leafMask;
lateMask    = (diseaseCore > 0.35) & leafMask;
healthyMask = (~GT) & leafMask;

meanHealthy = zeros(1, N);
meanEarly   = zeros(1, N);
meanLate    = zeros(1, N);
for k = 1:N
    band = Xd(:,:,k);
    meanHealthy(k) = mean(band(healthyMask));
    meanEarly(k)   = mean(band(earlyMask));
    meanLate(k)    = mean(band(lateMask));
end
meanHealthy = meanHealthy / max(meanHealthy);
meanEarly   = meanEarly   / max(meanEarly);
meanLate    = meanLate    / max(meanLate);

figure;
plot(wavelengths, meanHealthy, 'LineWidth', 2); hold on;
plot(wavelengths, meanEarly,   'LineWidth', 2);
plot(wavelengths, meanLate,    'LineWidth', 2);
xlabel('Wavelength (nm)'); ylabel('Normalized Reflectance');
title('Healthy vs Early vs Late Disease');
legend('Healthy','Early Disease','Late Disease'); grid on;

methods     = {diseaseMask_SAM, diseaseMask_EUC, diseaseMask_COMB};
methodNames = {'SAM', 'Euclidean', 'Combined+Spatial'};
results = zeros(4, 3);

fprintf('\n=== PERFORMANCE METRICS ===\n');
for m = 1:3
    pred = methods{m};
    p = pred(:);
    TP = sum(p & y_true);
    TN = sum(~p & ~y_true);
    FP = sum(p & ~y_true);
    FN = sum(~p & y_true);
    prec = TP / (TP + FP + eps);
    rec  = TP / (TP + FN + eps);
    f1   = 2 * prec * rec / (prec + rec + eps);
    acc  = (TP + TN) / numel(y_true);
    results(:,m) = [prec; rec; f1; acc];
    fprintf('\n%s:\n', methodNames{m});
    fprintf('  Precision : %.4f\n', prec);
    fprintf('  Recall    : %.4f\n', rec);
    fprintf('  F1 Score  : %.4f\n', f1);
    fprintf('  Accuracy  : %.4f\n', acc);
end

earlyRecall_NDVI   = sum(diseaseMask_NDVI(earlyMask))   / sum(earlyMask(:));
earlyRecall_RENDVI = sum(diseaseMask_RENDVI(earlyMask)) / sum(earlyMask(:));
earlyRecall_GNDVI  = sum(diseaseMask_GNDVI(earlyMask))  / sum(earlyMask(:));
fprintf('\nEarly Disease Recall:\n');
fprintf('NDVI:   %.3f\n', earlyRecall_NDVI);
fprintf('RENDVI: %.3f\n', earlyRecall_RENDVI);
fprintf('GNDVI:  %.3f\n', earlyRecall_GNDVI);

[~, bestVegIdx] = max([earlyRecall_NDVI, earlyRecall_RENDVI, earlyRecall_GNDVI]);
vegNames = {'NDVI', 'RENDVI', 'GNDVI'};
fprintf('Best vegetation index for early disease detection: %s\n', vegNames{bestVegIdx});

[~, bestIdx] = max(results(3,:));
bestMask = methods{bestIdx};

% TP/TN/FP/FN analysis for best method
TP_val = sum(bestMask(:) &  y_true);
TN_val = sum(~bestMask(:) & ~y_true);
FP_val = sum(bestMask(:) & ~y_true);
FN_val = sum(~bestMask(:) &  y_true);
falsePositiveRate = FP_val / (FP_val + TN_val + eps);
fprintf('\nBest Method: %s\n', methodNames{bestIdx});
fprintf('False Positive Rate: %.4f\n', falsePositiveRate);

%% Results figures
figure('Position', [100, 100, 1200, 400]);
subplot(1,3,1); imagesc(double(diseaseMask_SAM));  axis image off; colormap(gca, gray); title('SAM Detection');
subplot(1,3,2); imagesc(double(diseaseMask_EUC));  axis image off; colormap(gca, gray); title('Euclidean Detection');
subplot(1,3,3); imagesc(double(diseaseMask_COMB)); axis image off; colormap(gca, gray); title('Combined+Spatial Detection');

% Performance map (R = FP, G = TP, B = FN)
TP_map = bestMask &  GT;
FP_map = bestMask & ~GT;
FN_map = ~bestMask & GT;
performanceMap = zeros(H, W, 3);
performanceMap(:,:,1) = double(FP_map);
performanceMap(:,:,2) = double(TP_map);
performanceMap(:,:,3) = double(FN_map);
figure; imshow(performanceMap);
title(sprintf('Performance Map - Best: %s | Prec=%.3f Rec=%.3f F1=%.3f Acc=%.3f', ...
    methodNames{bestIdx}, results(1,bestIdx), results(2,bestIdx), ...
    results(3,bestIdx), results(4,bestIdx)), 'FontSize', 10);

% Confusion matrix
C = [TN_val, FP_val; FN_val, TP_val];
figure; imagesc(C); colormap(parula); colorbar;
textStrings = {'True Negative', 'False Positive'; 'False Negative', 'True Positive'};
for row = 1:2
    for col = 1:2
        text(col, row, sprintf('%s\n%d', textStrings{row,col}, C(row,col)), ...
            'HorizontalAlignment', 'center', ...
            'FontSize', 14, 'FontWeight', 'bold', 'Color', 'white');
    end
end
set(gca, 'XTick', [1 2], 'XTickLabel', {'Predicted Healthy','Predicted Diseased'}, ...
         'YTick', [1 2], 'YTickLabel', {'Actual Healthy','Actual Diseased'});
title(sprintf('Confusion Matrix - %s', methodNames{bestIdx}), 'FontSize', 12);

% Grouped metric bars
figure; bar(results', 'grouped');
set(gca, 'XTickLabel', methodNames, 'FontSize', 11);
ylabel('Score'); title('Performance Metrics by Method', 'FontSize', 12);
legend('Precision', 'Recall', 'F1 Score', 'Accuracy', 'Location', 'southeast');
ylim([0 1]); grid on;

%% ROC curve
scoreMap = 0.5 * sam_norm + 0.5 * euc_norm;
score = scoreMap(leafMask);
y = GT(leafMask);

thresholds = linspace(max(score), min(score), 200);
TPR = zeros(size(thresholds));
FPR = zeros(size(thresholds));
for t = 1:length(thresholds)
    pred = score >= thresholds(t);
    TP = sum(pred &  y);
    TN = sum(~pred & ~y);
    FP = sum(pred & ~y);
    FN = sum(~pred &  y);
    TPR(t) = TP / (TP + FN + eps);
    FPR(t) = FP / (FP + TN + eps);
end
AUC = trapz(FPR, TPR);

figure;
plot(FPR, TPR, 'LineWidth', 2); hold on;
plot([0 1], [0 1], 'k--', 'LineWidth', 1.5);
xlabel('False Positive Rate'); ylabel('True Positive Rate');
title(sprintf('ROC Curve - AUC = %.4f', AUC));
legend('ROC Curve', 'Random Classifier', 'Location', 'southeast');
grid on; xlim([0 1]); ylim([0 1]);
