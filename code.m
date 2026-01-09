clear all;
clc;
close all;

% Load images
I_1 = imread('C:\Users\91636\Desktop\New folder\UGP\Processing\Images3\Jet_0000.jpg'); %Path of the first image
I_2 = imread('C:\Users\91636\Desktop\New folder\UGP\Processing\Images3\Jet_0001.jpg'); %Path of the second image

% Define time parameter
t = 0.0000075; % Input the time gap between each image in seconds

% Define distance parameter
s = 70; % Calculate the height of the image and input it in mm

% Define Window parameters
width = 128; % Width of interrogation window in pixels
height = 128; % Height of interrogation window in pixels

% Define Multipass Factor
multipass_factor = 2; % This determines the size of the second interrogation window. Should be greater than 1

I_1flip=flipud(I_1);
I_2flip=flipud(I_2);

I_1gray=im2gray(I_1flip);
I_2gray=im2gray(I_2flip);

I1=imadjust(I_1gray);
I2 = imadjust(I_2gray);

% Get image dimensions
[ymax, xmax] = size(I1);

%calibration factor
calibration_factor = ymax / s;

% Window parameters
w_width = width;
w_height = height;

% Define grid with for image
xgrid = 0 : w_width/2 : xmax;
ygrid = 0 : w_height/2 : ymax;

% Count grid points
w_xcount = length(xgrid);
w_ycount = length(ygrid);

% Maximum expected displacement
x_disp_max = w_width / 2;
y_disp_max = w_height / 2;


% PASS 1


% Preallocate arrays
sx = zeros(w_xcount, w_ycount);
sy = zeros(w_xcount, w_ycount);

% Main processing loop
for i = 1:w_xcount
    for j = 1:w_ycount
        
        % Interrogation window in first image
        test_xmin = max(1, round(xgrid(i) - w_width/2));
        test_xmax = min(xmax, round(xgrid(i) + w_width/2));
        test_ymin = max(1, round(ygrid(j) - w_height/2));
        test_ymax = min(ymax, round(ygrid(j) + w_height/2));
        
        test_ima = I1(test_ymin:test_ymax, test_xmin:test_xmax);
        
        % Search region in second image
        search_xmin = max(1, test_xmin - x_disp_max);
        search_xmax = min(xmax, test_xmax + x_disp_max);
        search_ymin = max(1, test_ymin - y_disp_max);
        search_ymax = min(ymax, test_ymax + y_disp_max);

        test_imb = I2(search_ymin:search_ymax, search_xmin:search_xmax);

        % Noise calculation
        noise = I1(search_ymin:search_ymax, search_xmin:search_xmax);
        
        % Cross-correlation and noise
        correlation_noise = normxcorr2(test_ima, noise);
        [ypeak_noise, xpeak_noise] = find(correlation_noise == max(correlation_noise(:)), 1);

        correlation = normxcorr2(test_ima, test_imb);
        [ypeak, xpeak] = find(correlation == max(correlation(:)), 1);
        
        % Calculate displacement with noise displacement
        x_disp_noise = xpeak_noise - (size(test_ima, 2))/2 - x_disp_max;
        y_disp_noise = ypeak_noise - (size(test_ima, 1))/2 - y_disp_max;

        x_disp = xpeak - (size(test_ima, 2))/2 - x_disp_max;
        y_disp = ypeak - (size(test_ima, 1))/2 - y_disp_max;
        
        % Store results with noise subtracted
        sx(i, j) = max(-1 * (w_width/2), min(x_disp - x_disp_noise, w_width/2));
        sy(i, j) = max(-1 * (w_height/2), min(y_disp - y_disp_noise, w_height/2));
    end
end

% Interpolation for multipass

% Define finer grid for interpolation
interp_factor = multipass_factor;
xgrid_fine = 0 : (w_width/2)/interp_factor : xmax;
ygrid_fine = 0 : (w_height/2)/interp_factor : ymax;

% Count fine grid points
fine_xcount = length(xgrid_fine);
fine_ycount = length(ygrid_fine);

% Preallocate interpolated arrays
sx_interpolated = zeros(fine_xcount, fine_ycount);
sy_interpolated = zeros(fine_xcount, fine_ycount);

% Create interpolation grids
[X_fine, Y_fine] = meshgrid(xgrid_fine, ygrid_fine);

% Loop through all fine grid points
for i_fine = 1:fine_xcount
    for j_fine = 1:fine_ycount
        x_current = xgrid_fine(i_fine);
        y_current = ygrid_fine(j_fine);
        
        is_original_point = false;
        original_i = [];
        original_j = [];
        
        for i_orig = 1:w_xcount
            for j_orig = 1:w_ycount
                if abs(xgrid(i_orig) - x_current) < 1 && abs(ygrid(j_orig) - y_current) < 1
                    is_original_point = true;
                    original_i = i_orig;
                    original_j = j_orig;
                    break;
                end
            end
            if is_original_point
                break;
            end
        end
        
        if is_original_point
            % Use original vector for existing points
            sx_interpolated(i_fine, j_fine) = sx(original_i, original_j);
            sy_interpolated(i_fine, j_fine) = sy(original_i, original_j);
        else
            % Find the 4 closest original grid points for interpolation
            distances = zeros(w_xcount, w_ycount);
            
            % Calculate distances to all original grid points
            for i_orig = 1:w_xcount
                for j_orig = 1:w_ycount
                    dist_x = abs(xgrid(i_orig) - x_current);
                    dist_y = abs(ygrid(j_orig) - y_current);
                    distances(i_orig, j_orig) = sqrt(dist_x^2 + dist_y^2);
                end
            end
            
            % Find the 4 closest points
            [sorted_dist, linear_indices] = sort(distances(:), 'ascend');
            closest_points = linear_indices(1:4);
            
            % Extract coordinates and values of closest points
            total_weights = 0;
            sx_weighted = 0;
            sy_weighted = 0;
            
            for k = 1:4
                [i_close, j_close] = ind2sub([w_xcount, w_ycount], closest_points(k));
                dist = distances(i_close, j_close);
                
                % Use inverse distance weighting
                if dist < 1
                    weight = 1;
                else
                    weight = 1 / dist;
                end
                
                total_weights = total_weights + weight;
                sx_weighted = sx_weighted + weight * sx(i_close, j_close);
                sy_weighted = sy_weighted + weight * sy(i_close, j_close);
            end
            
            % Normalize by total weights
            sx_interpolated(i_fine, j_fine) = sx_weighted / total_weights;
            sy_interpolated(i_fine, j_fine) = sy_weighted / total_weights;
        end
    end
end


% PASS 2


% Preallocate arrays
sx_pass = zeros(fine_xcount, fine_ycount);
sy_pass = zeros(fine_xcount, fine_ycount);

% Main processing loop
for i_fine = 1:fine_xcount
    for j_fine = 1:fine_ycount

        % Interrogation window in first image
        test_xmin_pass = max(1, round(xgrid_fine(i_fine) - w_width / 2));
        test_xmax_pass = min(xmax, round(xgrid_fine(i_fine) + w_width / 2));
        test_ymin_pass = max(1, round(ygrid_fine(j_fine) - w_height / 2 ));
        test_ymax_pass = min(ymax, round(ygrid_fine(j_fine) + w_height / 2));

        test_ima_pass = I1(test_ymin_pass:test_ymax_pass, test_xmin_pass:test_xmax_pass);

        % Search region in second image
        search_xmin_pass = round(max(1, test_xmin_pass - (x_disp_max / interp_factor) + sx_interpolated(i_fine, j_fine)));
        search_xmax_pass = round(min(xmax, test_xmax_pass + (x_disp_max / interp_factor) + sx_interpolated(i_fine, j_fine)));
        search_ymin_pass = round(max(1, test_ymin_pass - (y_disp_max / interp_factor) + sy_interpolated(i_fine, j_fine)));
        search_ymax_pass = round(min(ymax, test_ymax_pass + (y_disp_max / interp_factor) + sy_interpolated(i_fine, j_fine)));

        test_imb_pass = I2(search_ymin_pass:search_ymax_pass, search_xmin_pass:search_xmax_pass);

        % Noise calculation
        noise_pass = I1(search_ymin_pass:search_ymax_pass, search_xmin_pass:search_xmax_pass);

        % Cross-correlation and noise
        correlation_noise_pass = normxcorr2(test_ima_pass, noise_pass);
        [ypeak_noise_pass, xpeak_noise_pass] = find(correlation_noise_pass == max(correlation_noise_pass(:)), 1);

        correlation_pass = normxcorr2(test_ima_pass, test_imb_pass);
        [ypeak_pass, xpeak_pass] = find(correlation_pass == max(correlation_pass(:)), 1);

        % Calculate displacement with noise displacement
        x_disp_noise_pass = xpeak_noise_pass - (size(test_ima_pass, 2))/2 - x_disp_max;
        y_disp_noise_pass = ypeak_noise_pass - (size(test_ima_pass, 1))/2 - y_disp_max;

        x_disp_pass = xpeak_pass - (size(test_ima_pass, 2))/2 - x_disp_max;
        y_disp_pass = ypeak_pass - (size(test_ima_pass, 1))/2 - y_disp_max;

        % Store results with noise subtracted
        sx_pass(i_fine, j_fine) = max(-1 * (w_width/(2 * interp_factor)), min(x_disp_pass - x_disp_noise_pass, w_width/(2 * interp_factor)));
        sy_pass(i_fine, j_fine) = max(-1 * (w_height/(2 * interp_factor)), min(y_disp_pass - y_disp_noise_pass, w_height/(2 * interp_factor)));
    end
end

% Guassian method to remove extreme values

%x direction
data_x = sx_pass(:);

mean_x = mean(data_x);  % mean
std_x = std(data_x);  % standard deviation

upper_fence_x = mean_x + (3 * std_x);
lower_fence_x = mean_x - (3 * std_x);

% fprintf('mean: %.4f\n', mean_x);
% fprintf('standard deviation: %.4f\n', std_x);
% 
% fprintf('upper fence: %.4f\n', upper_fence_x);
% fprintf('lower fence: %.4f\n', lower_fence_x);

%y direction
data_y = sy_pass(:);

mean_y = mean(data_y);  % mean
std_y = std(data_y);  % standard deviation

upper_fence_y = mean_y + (3 * std_y);
lower_fence_y = mean_y - (3 * std_y);

% fprintf('mean: %.4f\n', mean_y);
% fprintf('standard deviation: %.4f\n', std_y);
% 
% fprintf('upper fence: %.4f\n', upper_fence_y);
% fprintf('lower fence: %.4f\n', lower_fence_y);

% Storing values with the limits
sx_limited = zeros(fine_xcount, fine_ycount);
sy_limited = zeros(fine_xcount, fine_ycount);

for i = 1:fine_xcount
    for j = 1:fine_ycount

        sx_limited(i, j) = max(lower_fence_x, min(sx_pass(i, j), upper_fence_x));
        sy_limited(i, j) = max(lower_fence_y, min(sy_pass(i, j), upper_fence_y));

    end
end

% Interpolation for smoothness

% Define finer grid for interpolation
interp_factor_again = w_width/2;
xgrid_fine_again = 0 : (w_width/2)/interp_factor_again : xmax;
ygrid_fine_again = 0 : (w_height/2)/interp_factor_again : ymax;

% Count fine grid points
fine_xcount_again = length(xgrid_fine_again);
fine_ycount_again = length(ygrid_fine_again);

% Preallocate interpolated arrays
sx_interpolated_again = zeros(fine_xcount_again, fine_ycount_again);
sy_interpolated_again = zeros(fine_xcount_again, fine_ycount_again);

% Create interpolation grids
[X_fine_again, Y_fine_again] = meshgrid(xgrid_fine_again, ygrid_fine_again);

% Loop through all fine grid points
for i_fine_again = 1:fine_xcount_again
    for j_fine_again = 1:fine_ycount_again
        x_current_again = xgrid_fine_again(i_fine_again);
        y_current_again = ygrid_fine_again(j_fine_again);
        
        is_original_point_again = false;
        original_i_again = [];
        original_j_again = [];
        
        for i_orig_again = 1:fine_xcount
            for j_orig_again = 1:fine_ycount
                if abs(xgrid_fine(i_orig_again) - x_current_again) < 1 && abs(ygrid_fine(j_orig_again) - y_current_again) < 1
                    is_original_point_again = true;
                    original_i_again = i_orig_again;
                    original_j_again = j_orig_again;
                    break;
                end
            end
            if is_original_point_again
                break;
            end
        end
        
        if is_original_point_again
            % Use original vector for existing points
            sx_interpolated_again(i_fine_again, j_fine_again) = sx_limited(original_i_again, original_j_again);
            sy_interpolated_again(i_fine_again, j_fine_again) = sy_limited(original_i_again, original_j_again);
        else
            % Find the 4 closest original grid points for interpolation
            distances_again = zeros(fine_xcount, fine_ycount);
            
            % Calculate distances to all original grid points
            for i_orig_again = 1:fine_xcount
                for j_orig_again = 1:fine_ycount
                    dist_x_again = abs(xgrid_fine(i_orig_again) - x_current_again);
                    dist_y_again = abs(ygrid_fine(j_orig_again) - y_current_again);
                    distances_again(i_orig_again, j_orig_again) = sqrt(dist_x_again^2 + dist_y_again^2);
                end
            end
            
            % Find the 4 closest points
            [sorted_dist_again, linear_indices_again] = sort(distances_again(:), 'ascend');
            closest_points_again = linear_indices_again(1:4);
            
            % Extract coordinates and values of closest points
            total_weights_again = 0;
            sx_weighted_again = 0;
            sy_weighted_again = 0;
            
            for k_again = 1:4
                [i_close_again, j_close_again] = ind2sub([fine_xcount, fine_ycount], closest_points_again(k_again));
                dist_again = distances_again(i_close_again, j_close_again);
                
                % Use inverse distance weighting
                if dist_again < 1
                    weight_again = 1;
                else
                    weight_again = 1 / dist_again;
                end
                
                total_weights_again = total_weights_again + weight_again;
                sx_weighted_again = sx_weighted_again + weight_again * sx_limited(i_close_again, j_close_again);
                sy_weighted_again = sy_weighted_again + weight_again * sy_limited(i_close_again, j_close_again);
            end
            
            % Normalize by total weights
            sx_interpolated_again(i_fine_again, j_fine_again) = sx_weighted_again / total_weights_again;
            sy_interpolated_again(i_fine_again, j_fine_again) = sy_weighted_again / total_weights_again;
        end
    end
end

[X, Y] = meshgrid(xgrid_fine, ygrid_fine);

velocity_magnitude = sqrt(sx_interpolated_again.^2 + sy_interpolated_again.^2)/(t * 16000);

% Create figure
figure;
hold on;

% Plot velocity magnitude heatmap
imagesc(xgrid_fine_again, ygrid_fine_again, velocity_magnitude');
axis image;
colormap(jet);
colorbar;

%Plot displacement vectors
quiver(X, Y, sx_limited'*1, sy_limited'*1, 1, 'k', 'LineWidth', 0.2);

xticks = get(gca, 'XTick');
yticks = get(gca, 'YTick');
set(gca, 'XTickLabel', xticks/calibration_factor);
set(gca, 'YTickLabel', yticks/calibration_factor);

title('Velocity Magnitude with Displacement Vectors');
xlabel('X Position (mm)');
ylabel('Y Position (mm)');
hold off;

% Display vector field size
fprintf('Vector field size: %d×%d\n', size(sx_limited, 1), size(sx_limited, 2));