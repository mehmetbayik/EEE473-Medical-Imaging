%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Corrected Script: Apply Motion Simulation Using motion_para.m
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% 1. Load K-Space Data
% Replace 'demo_kspace.mat' and 'kspace' with your actual file and variable names
load('demo_kspace.mat', 'kspace');  % 'kspace' is [yres xres zres]
ks = kspace;

%% 2. Define Slice Range to Process
[yres, xres, zres] = size(ks);
num_slices_to_process = 5;  % Adjust as needed
%mid_slice = round(zres / 2);
mid_slice = 168;
start_slice = max(1, mid_slice - floor(num_slices_to_process / 2));
end_slice = min(zres, mid_slice + ceil(num_slices_to_process / 2) - 1);

slice_ids = start_slice:end_slice;
% Slice indices to process

fprintf('Processing slices %d to %d out of %d total slices.\n', start_slice, end_slice, zres);

%% 3. Extract Subset of K-Space
ks_subset = ks(:, :, slice_ids);

%% 4. Define Motion Scenario
% Define motion scenario structure 'm_scen'
m_scen.ap.type = "Periodic (Continuous)";    % Anteroposterior Translation
m_scen.ap.strength = "Moderate";

m_scen.rl.type = "Linear (Continuous)";      % Right-Left Translation
m_scen.rl.strength = "Moderate";

m_scen.is.type = "Nonlinear (Continuous)";   % Inferior-Superior Translation
m_scen.is.strength = "Severe";

m_scen.yaw.type = "Sudden";                  % Yaw Rotation
m_scen.yaw.strength = "Moderate";

m_scen.pitch.type = "Periodic (Continuous)"; % Pitch Rotation
m_scen.pitch.strength = "Severe";

m_scen.roll.type = "Linear (Continuous)";    % Roll Rotation
m_scen.roll.strength = "Moderate";

%% 5. Generate Motion Parameters Using motion_para.m
az = 16;          % Example value based on your dataset
tr = 2;           % Repetition time in seconds (example value)
scantime = yres;  % Number of k-space lines

% Generate motion parameters
motion = motion_para(az, m_scen, tr, scantime);  % [scantime x 6]

%% 6. Define Trajectory Parameters
% trajec_subset: Matrix indicating which motion parameters to apply to each line
% For simplicity, we'll apply the same trajectory to all lines
% Here, we define 'trajec_subset' as a matrix of ones
% If you have different trajectories, modify accordingly

trajec_subset = ones(yres, num_slices_to_process);  % [yres x num_slices_to_process]



%% 8. Apply Motion Simulation to K-Space Subset
output_ks_subset = zeros(size(ks_subset));


for slice = 1:num_slices_to_process
    for line = 1:yres
        % Extract motion parameters for this line
        current_motion = motion(line, :);  % [1 x 6] motion subset
        
        % Extract current k-space line data
        ks_line = squeeze(ks_subset(line, slice, :))';  % [1 x xres]
        
        % Apply motion_simul to obtain motion-affected k-space line
        k_motion = motion_simul(ks_line, trajec_subset(line, slice), current_motion);  % [1 x xres]
        
        % Preserve original magnitudes
        original_magnitude = abs(ks_line);
        
        % Extract new phases from the motion-affected k-space line
        motion_phase = angle(k_motion);
        
        % Combine original magnitudes with new phases
        k_final = original_magnitude .* exp(1i * motion_phase);
        
        % Store the final k-space line
        output_ks_subset(line, slice, :) = k_final;
    end
end

%% 8. Replace Processed Subset Back into Full K-Space
ks_modified = ks;
ks_modified(:, :, slice_ids) = output_ks_subset;

%% 9. Reconstruct Images from Modified K-Space
img_modified = ifftn(ifftshift(ks_modified));
img_original = ifftn(ifftshift(ks));

%% 10. Normalize Images for Display
% Compute absolute values
img_original_mag = abs(img_original);
img_modified_mag = abs(img_modified);

% Compute global maximum for consistent scaling
global_max = max([max(img_original_mag(:)), max(img_modified_mag(:))]);

% Avoid division by zero
if global_max == 0
    global_max = 1;
end

% Normalize images globally
img_original_norm = img_original_mag / global_max;
img_modified_norm = img_modified_mag / global_max;

%% 11. Visualize the Results
display_slice = mid_slice;  % Change as needed

figure('Name', 'Original vs. Motion-Affected Image', 'NumberTitle', 'off');

subplot(1,2,1);
imshow(img_original_norm(:, :, display_slice), []);
axis off; colormap gray;
title('Original Image');

subplot(1,2,2);
imshow(img_modified_norm(:, :, display_slice), []);
axis off; colormap gray;
title('Motion-Affected Image');

%% 12. Save or Export Results
% Save the modified k-space
save('demo_kspace_motion.mat', 'ks_modified');

% Normalize the image data to [0, 1] and save as PNG
img_to_save = img_modified_mag(:, :, display_slice);
img_norm = img_to_save - min(img_to_save(:));
img_norm = img_norm / max(img_norm(:));
img_uint8 = uint8(255 * img_norm);
imwrite(img_uint8, 'demo_motion.png');

fprintf('Motion simulation completed with magnitudes preserved and results saved.\n');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Supporting Function: motion_simul.m (Sample Implementation)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function k_motion = motion_simul(k_space_line, trajec, motion_params)
    % motion_simul applies motion-induced phase shifts to a k-space line
    %
    % Inputs:
    %   k_space_line - [1 x xres] complex k-space data
    %   trajec       - Trajectory information (unused in this sample implementation)
    %   motion_params - [1 x 6] motion parameters [transy, transx, transz, yaw, pitch, roll]
    %
    % Output:
    %   k_motion - [1 x xres] motion-affected k-space data
    
    % Sample Implementation:
    % Compute total phase shift based on motion parameters
    % For simplicity, we'll assume that each motion parameter contributes
    % to the phase shift linearly. Adjust this according to your motion model.
    
    % Extract motion parameters
    transy = motion_params(1);  % Translation in Y
    transx = motion_params(2);  % Translation in X
    transz = motion_params(3);  % Translation in Z
    yaw   = motion_params(4);  % Rotation around Z-axis
    pitch = motion_params(5);  % Rotation around Y-axis
    roll  = motion_params(6);  % Rotation around X-axis
    
    % Compute phase shift for each k-space point
    % This is a simplified model. Replace with your actual phase shift computation.
    % For example, phase_shift = 2 * pi * (transx * kx + transy * ky + ...);
    
    xres = length(k_space_line);
    kx = linspace(-0.5, 0.5, xres);  % Normalized frequency coordinates
    ky = 0; % Assuming single-line (ky=0). Modify if needed.
    
    % Example: Apply a simple phase shift based on translations and rotations
    phase_shift = 2 * pi * (transx * kx + transy * ky) + ...
                  yaw + pitch + roll;  % Simplified phase shift
    
    % Apply phase shift
    k_motion = abs(k_space_line) .* exp(1i * phase_shift);
end
