% Simulate Motion Artifacts in MRI K-Space Data

clear; clc; close all;

% Load txt (PATH: splitData{1,1}, IMAGE_ID: splitData{1,2})
lines = readlines('t1w_files.txt');
splitData = split(lines, ','); 

start_id = 4;
end_id = 4;

for i = start_id:end_id

    % 1. Load K-Space Data
    filename = splitData{i,1};
    imageid = splitData{i,2};
    disp([int2str(i),'. Image is processing with filename: ', filename, ' and with ID: ', imageid]);
    img = niftiread(filename);
    data = double(img);
    %disp(['Image shape: ', mat2str(size(data))]);

    kspace = fftn(data);
    kspace = fftshift(kspace);
    ks = kspace;

    % 2. Define Slice Range to Process
    [yres, xres, zres] = size(ks);
    num_slices_to_process = 11; 
    mid_slice = 172;
    display_slice = mid_slice;
    start_slice = max(1, mid_slice - floor(num_slices_to_process / 2));
    end_slice = min(zres, mid_slice + ceil(num_slices_to_process / 2) - 1);
    slice_ids = start_slice:end_slice;

    %fprintf('Processing slices %d to %d out of %d total slices.\n', start_slice, end_slice, zres);

    % Start Time
    tic

    % 3. Extract Subset of K-Space
    ks_subset = ks(:, :, slice_ids);

    % 4. Define Trajectory Parameters
    % trajec: Matrix indicating which motion parameters to apply to each line
    % currently, we apply the same motion to all lines
    trajec_subset = ones(yres, num_slices_to_process);  % [yres x zres_subset]

    % 4. Define Motion Parameters
    %transy: Translation along the Y-axis (voxel units).
    %transx: Translation along the X-axis (voxel units).
    %transz: Translation along the Z-axis (voxel units).
    %yaw: Rotation around the Y-axis (degrees).
    %pitch: Rotation around the X-axis (degrees).
    %roll: Rotation around the Z-axis (degrees).

    % Define Motion Parameters Based on scantime
    scantime = 357; % Define scantime based on TR = 0.06 and yres = 192 and slice_num = 31
    motion_subset = zeros(scantime, 6);
    
    % Generate random motion parameters over scantime
    transy = randi([50, 150], scantime, 1);
    transx = randi([50, 200], scantime, 1); 
    transz = randi([50, 200], scantime, 1);
    
    % Set rotation parameters to zero
    yaw = zeros(scantime, 1);
    pitch = zeros(scantime, 1);
    roll = zeros(scantime, 1); 
    
    % Combine all motion parameters into motion_subset
    motion_subset(:, 1) = transy;
    motion_subset(:, 2) = transx;
    motion_subset(:, 3) = transz;
    motion_subset(:, 4) = yaw;
    motion_subset(:, 5) = pitch;
    motion_subset(:, 6) = roll;

    motion_subset = [transy, transx, transz, yaw, pitch, roll];

    % 5. Apply motion_simul function to Subset
    output_ks_subset = motion_simul(ks_subset, trajec_subset, motion_subset);

    % 6. Replace Processed Subset Back into Full K-Space
    ks_modified = ks;
    ks_modified(:, :, slice_ids) = output_ks_subset;

    % 7. Reconstruct Image from Modified K-Space
    img_modified = ifftn(ifftshift(ks_modified));
    img_original = ifftn(ifftshift(ks));

    
    %8. Visualize the Results
    figure;
    subplot(1,2,1);
    imshow(img_original(:, :, display_slice), []);
    axis off; colormap gray;
    title('Original Image');

    subplot(1,2,2);
    %imshow(abs(img_modified(:, :, display_slice)), []);
    %Take real parts
    imshow(real(img_modified(:, :, display_slice)), []);
    axis off; colormap gray;
    title('Motion-Affected Image');

    % % Save Plot
    % saveas(gcf, 'demo_motion_results.png');

    % 9. Save or Export Results
    % Save the modified k-space and images if needed
    % save('demo_kspace_motion.mat', 'ks_modified'); 
    %}

    % 10. Save Images as PNG

    % Original Image
    % % Normalize the image data to [0, 1]
    % img_to_save = real(img_original(:, :, display_slice));
    % img_norm = img_to_save - min(img_to_save(:));
    % img_norm = img_norm / max(img_norm(:));
    % img_uint8 = uint8(255 * img_norm);
    % % imwrite(img_uint8, ['dataset\',imageid,'_original','.png']);
    % imshow(img_uint8)
    % 
    % % Modified Image
    % % Normalize the image data to [0, 1]
    % img_to_save_m = real(img_modified(:, :, display_slice));
    % img_norm_m = img_to_save_m - min(img_to_save_m(:));
    % img_norm_m = img_norm_m / max(img_norm_m(:));
    % img_uint8_m = uint8(255 * img_norm_m);
    % % % Save as PNG
    % % imwrite(img_uint8_m, ['dataset\',imageid,'_motion','.png']);
    % imshow(img_uint8_m)

    % End Time
    toc;
    t2 = toc * (end_id - i)/60;
    fprintf('Remaining images: %d\n', end_id - i);
    fprintf('Remaining time: %d\n', t2);

end


function [ output_ks ] = motion_simul(ks, trajec, motion)

    if max(abs(motion(:))) == 0
        output_ks = ks;
        return
    end

    [yres, xres, zres] = size(ks);
    ms = size(motion,1);
    ts = max(trajec(:));

    if ts > ms
        error(strcat('motion matrix size [',num2str(ms),'] =/=',' max value of trajectory matrix [', num2str(ts),']'))
    end
    clear ms

    output_ks = ks;

    ky = linspace(-pi,pi-2*pi*(1/yres),yres);
    kx = linspace(-pi,pi-2*pi*(1/xres),xres);
    kz = linspace(-pi,pi-2*pi*(1/zres),zres);


    tra_y = size(trajec,1);
    tra_z = size(trajec,2);
    for zz = 1:tra_z
        for yy = 1:tra_y
            
            ii = trajec(yy,zz);

            transy = motion(ii,1);  % transy
            transx = motion(ii,2); % transx
            transz = motion(ii,3); % transz

            yaw = motion(ii,4); % yaw
            pitch = motion(ii,5); % pitch
            roll = motion(ii,6); % roll

            y_phase = exp(-1i * ky * transy).';      
            x_phase = exp(-1i * kx * transx);        

            xy_phase = y_phase(yy) * x_phase;
            output_ks(yy,:, zz) = (xy_phase .* squeeze(ks(yy,:, zz)));
            
            
            tmp = fftc(output_ks, zres,3);
            
            z_phase = exp(-1i * kz * transz).';       
            tmp(yy,:, zz) = (z_phase(zz) .* squeeze(tmp(yy,:, zz)));
            
    
            tmp1 = ifftc(tmp, zres, 3);
            clear tmp


            temp_vol = ifft2c(tmp1);
            clear tmp1

            if yaw
                for ll = 1:yres
                    temp_cor_view =  imrotate(transpose(squeeze(temp_vol(ll,:,:))),yaw,'bilinear','crop');
                    temp_vol(ll,:,:) = transpose(temp_cor_view);
                end
            end
            if pitch
                for cc = 1:xres
                    temp_sag_view = imrotate(transpose(squeeze(temp_vol(:,cc,:))),pitch,'bilinear','crop');
                    temp_vol(:,cc,:) = transpose(temp_sag_view);
                end
            end
            if roll
    %             for zz = 1:zres
                    temp_vol(:,:,zz) = imrotate(temp_vol(:,:,zz),roll,'bilinear','crop');
    %             end
            end
            
            tmp_ks = fft2c(temp_vol);
            clear temp_vol
            
            output_ks(yy,:,zz) = tmp_ks(yy,:,zz);
            clear tmp_ks
            
            
        end
    end

    end
        
        
    
function [ img ] = fft2c( input_image )
    % 2d centered fft
    
    img = fftshift(fftshift(fft2(ifftshift(ifftshift(input_image,2 ),1 )),1),2 );
    
    end
    
function [ xout ] = fftc( x , n , dim )
    % xout = fftshift(fft(ifftshift(x),n,dim));
    
    xout = fftshift(fft(ifftshift(x),n,dim));
    
end

function [ img ] = ifft2c( input_image )
    % 2d centered ifft
    
    img = fftshift(fftshift(ifft2(ifftshift(ifftshift(input_image,2 ),1 )),1),2 );
    
    end
        
function [ xout ] = ifftc( x , n , dim )
    % xout = fftshift(fft(ifftshift(x),n,dim));
    
    xout = fftshift(ifft(ifftshift(x),n,dim));
    
    end