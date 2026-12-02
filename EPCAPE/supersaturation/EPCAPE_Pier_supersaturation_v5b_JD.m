%% TITLE: EPCAPE_Pier_Supersaturation_v5b.m
% 
% PURPOSE: 
% 
% INPUTS: --
% 
% OUTPUTS: --
% 
% AUTHOR: Jeramy Dedrick
%         Scripps Institution of Oceanography, La Jolla, CA
%         17 July 2025
%         Edited: 22 July 2025
 


clear all; close all; clc
format long

WD = cd;

% fig_out_png = '/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_eval_codes/Supersat_Estimation/figures/v4_Soledad_cloud';
% fig_out_eps = '/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_eval_codes/Supersat_Estimation/figures/v4_Soledad_cloud';

% data output folder
data_out_dir =  strcat(WD(1:end-4), 'data/');

matlab_colors = [0, 0.4470, 0.7410;
          	    0.8500, 0.3250, 0.0980;        	
          	    0.9290, 0.6940, 0.1250;
          	    0.4940, 0.1840, 0.5560;        	
          	    0.4660, 0.6740, 0.1880;
          	    0.3010, 0.7450, 0.9330;          	
          	    0.6350, 0.0780, 0.1840];

%% Read data 
close all; clc

% NDROP VAP
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/ARM_data_read/data_out/EPCAPE_NDROP.mat')

% ARM SMPS
Pier_SMPS_d_mid     = struct2array(load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/ARM_data_read/data_out/EPCAPE_SMPS.mat', 'SMPS_d_mid')) ./ 1000;
Pier_SMPS_PNSD_5min = struct2array(load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/ARM_data_read/data_out/EPCAPE_SMPS.mat', 'SMPS_PNSD_5min'));
Pier_SMPS_time_5min = struct2array(load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/ARM_data_read/data_out/EPCAPE_SMPS.mat', 'SMPS_time_5min'));
dlogDp_Pier_SMPS = [];
for i = 1:length(Pier_SMPS_d_mid)-1
    dlogDp_Pier_SMPS(i+1) = log10(Pier_SMPS_d_mid(i+1)) - log10(Pier_SMPS_d_mid(i));
end
dlogDp_Pier_SMPS(1) = dlogDp_Pier_SMPS(2);
Pier_SMPS_NSD_5min = Pier_SMPS_PNSD_5min .* dlogDp_Pier_SMPS';

% Berta Pier/Soledad kappa and corrected CCN
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_eval_codes/CCNclosure/EPCAPE_Pier_CCNclosure_vNov2025');
Pier_CCN_corrected_30min    = Pier_CCN_corrected_kappa_SSDust_low_salt_30min;
Pier_kappa_30min            = Berta_pier_kappa_noSSnoDust_retime_30min;
Soledad_kappa_5min          = Berta_soledad_kappa_noSSnoDust_retime_5min;


% INTERPSONDE data
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/ARM_data_read/data_out/EPCAPE_interpsonde.mat')

% doppler lidar data (Pier)
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/ARM_data_read/data_out/EPCAPE_DL_pier_10min.mat')

% KAZR updraft data (Pier)
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_eval_codes/turbulence/data/EPCAPE_ARSCL_KAZR_turbulence_alldata.mat')

% TSI
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/ARM_data_read/data_out/EPCAPE_TSI.mat')

% Pier Mode Fits
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/mode_fitting/EPCAPE_Pier_PNSD_FittedModes_v20250724.mat')

% Pier Hoppel Min
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/mode_fitting/EPCAPE_Pier_HoppelMin_Osawa_v20250724.mat')

% FM data
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/FM120_out/20250131_EPCAPE_FM120data.mat')

% SEMS CVI size distributions 
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/SEMS_cvi_filtered/EPCAPE_SEMS_cvi_filtered_20250210.mat')

% ARMBE (for cloud fraction)
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/ARM_data_read/data_out/EPCAPE_ARMBE.mat')

% Pier k means cluster
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/mode_fitting/EPCAPE_Pier_PNSD_kmeans_Osawa_v20250724.mat')

% read Williams/Dedrick cloud classification
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/Williams_cloud_events/EPCAPE_Cloud_Events_WilliamsDedrick_5min_20250104.mat')

% doppler lidar turbulence calculations (SoledadCloud)
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_eval_codes/turbulence/data/EPCAPE_DL_pier_turbulence_SoledadCloud_v3.mat')

% doppler lidar turbulence calculations (LowCloud)
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_eval_codes/turbulence/data/EPCAPE_DL_pier_turbulence_LowCloud_v1.mat')

% ARSCL KAZR 
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/ARM_data_read/data_out/EPCAPE_ARSCL_KAZR_1min.mat')

% thermodynamic variables
load('/Users/jdedrick/Documents/UCSD_postdoc_research/EPCAPE/data_processing/Thermodynamic_Retrievals/EPCAPE_sonde_LtsEisLcl.mat')


CCN_supersat_pier = [0.1 0.2 0.4 0.6 0.8 1.0];



%% Match Data Times
close all; clc

% create time grids
startTime          = datetime(2023, 2, 15, 0, 0, 0);
endTime            = datetime(2024, 2, 15, 0, 0, 0);
EPCAPE_time_1min   = startTime:minutes(1):endTime;
EPCAPE_time_5min   = startTime:minutes(5):endTime;
EPCAPE_time_10min  = startTime:minutes(10):endTime;
EPCAPE_time_15min  = startTime:minutes(15):endTime;
EPCAPE_time_30min  = startTime:minutes(30):endTime;
EPCAPE_time_1hr    = startTime:hours(1):endTime;
EPCAPE_time_2hr    = startTime:hours(2):endTime;
EPCAPE_time_3hr    = startTime:hours(3):endTime;

EPCAPE_time_datenum_1min   = datenum(EPCAPE_time_1min)';
EPCAPE_time_datenum_5min   = datenum(EPCAPE_time_5min)';
EPCAPE_time_datenum_15min  = datenum(EPCAPE_time_15min)';
EPCAPE_time_datenum_30min  = datenum(EPCAPE_time_30min)';
EPCAPE_time_datenum_1hr    = datenum(EPCAPE_time_1hr)';
EPCAPE_time_datenum_2hr    = datenum(EPCAPE_time_2hr)';
EPCAPE_time_datenum_3hr    = datenum(EPCAPE_time_3hr)';



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% TSI %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
TSI_timetable = timetable(datetime(TSI_time_1min', 'ConvertFrom', 'datenum'), ...
                          TSI_CF_1min');
TSI_retime_1min = retime(TSI_timetable, EPCAPE_time_1min, 'mean');
TSI_CF_retime_1min = TSI_retime_1min.Var1';
TSI_retime_10min = retime(TSI_timetable, EPCAPE_time_10min, 'mean');
TSI_CF_retime_10min = TSI_retime_10min.Var1';
TSI_retime_1hr = retime(TSI_timetable, EPCAPE_time_1hr, 'mean');
TSI_CF_retime_1hr = TSI_retime_1hr.Var1';
TSI_retime_30min = retime(TSI_timetable, EPCAPE_time_30min, 'mean');
TSI_CF_retime_30min = TSI_retime_30min.Var1';
TSI_retime_5min = retime(TSI_timetable, EPCAPE_time_5min, 'mean');
TSI_CF_retime_5min = TSI_retime_5min.Var1';
TSI_retime_2hr = retime(TSI_timetable, EPCAPE_time_2hr, 'mean');
TSI_CF_retime_2hr = TSI_retime_2hr.Var1';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% ARSCL KAZR %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
KAZR_raw_timetable = timetable(datetime(ARSCL_KAZR_time_1min', 'ConvertFrom', 'datenum'), ...
                                        ARSCL_KAZR_cloud_base_1min');
KAZR_raw_retime_1min         = retime(KAZR_raw_timetable, EPCAPE_time_1min, 'mean');
ARSCL_cloud_base_retime_1min = KAZR_raw_retime_1min.Var1';
KAZR_raw_retime_10min         = retime(KAZR_raw_timetable, EPCAPE_time_10min, 'mean');
ARSCL_cloud_base_retime_10min = KAZR_raw_retime_10min.Var1';
KAZR_raw_retime_1hr         = retime(KAZR_raw_timetable, EPCAPE_time_1hr, 'mean');
ARSCL_cloud_base_retime_1hr = KAZR_raw_retime_1hr.Var1';
KAZR_raw_retime_30min         = retime(KAZR_raw_timetable, EPCAPE_time_30min, 'mean');
ARSCL_cloud_base_retime_30min = KAZR_raw_retime_30min.Var1';
KAZR_raw_retime_5min       = retime(KAZR_raw_timetable, EPCAPE_time_5min, 'mean');
ARSCL_cloud_base_retime_5min = KAZR_raw_retime_5min.Var1';
KAZR_raw_retime_2hr          = retime(KAZR_raw_timetable, EPCAPE_time_2hr, 'mean');
ARSCL_cloud_base_retime_2hr  = KAZR_raw_retime_2hr.Var1';


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Thermo %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
thermo_timetable = timetable(datetime(EPCAPE_15min', 'ConvertFrom', 'datenum'), ...
                          sonde_EIS_15min',...
                          sonde_LCL_15min',...
                          sonde_LTS_15min');
thermo_retime_15min = retime(thermo_timetable, EPCAPE_time_15min, 'mean');
EIS_retime_15min = thermo_retime_15min.Var1';
LCL_retime_15min = thermo_retime_15min.Var2';
LTS_retime_15min = thermo_retime_15min.Var3';
thermo_retime_30min = retime(thermo_timetable, EPCAPE_time_30min, 'mean');
EIS_retime_30min = thermo_retime_30min.Var1';
LCL_retime_30min = thermo_retime_30min.Var2';
LTS_retime_30min = thermo_retime_30min.Var3';
thermo_retime_1hr = retime(thermo_timetable, EPCAPE_time_1hr, 'mean');
EIS_retime_1hr = thermo_retime_1hr.Var1';
LCL_retime_1hr = thermo_retime_1hr.Var2';
LTS_retime_1hr = thermo_retime_1hr.Var3';
thermo_retime_2hr = retime(thermo_timetable, EPCAPE_time_2hr, 'mean');
EIS_retime_2hr = thermo_retime_2hr.Var1';
LCL_retime_2hr = thermo_retime_2hr.Var2';
LTS_retime_2hr = thermo_retime_2hr.Var3';

% Downscale 15-min thermo to 1 minutes (repetiton)
thermo_downscale_timetable_1min = retime(thermo_retime_15min,...
                                         'regular', ...
                                         'previous', ...
                                         'TimeStep', minutes(1));
EIS_retime_1min = thermo_downscale_timetable_1min.Var1';
LCL_retime_1min = thermo_downscale_timetable_1min.Var2';
LTS_retime_1min = thermo_downscale_timetable_1min.Var3';


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% NDROP %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
NROP_timetable = timetable(datetime(NDROP_time_1min', 'ConvertFrom', 'datenum'), ...
                           NDROP_tauc_1min',... % 1
                           NDROP_lwp_meas_1min',... % 2
                           NDROP_CTH_1min',... % 3
                           NDROP_CBH_1min',... % 4
                           NDROP_cloud_dz_1min',... % 5
                           NDROP_Nd_1min', ... % 6
                           NDROP_base_type_1min'); % 7
NDROP_retime_1min = retime(NROP_timetable, EPCAPE_time_1min, 'mean');
NDROP_tauc_retime_1min      = NDROP_retime_1min.Var1';
NDROP_lwp_meas_retime_1min  = NDROP_retime_1min.Var2';
NDROP_lwp_meas_retime_1min(TSI_CF_retime_1min<0.9) = NaN;
NDROP_CTH_retime_1min       = NDROP_retime_1min.Var3';
NDROP_CBH_retime_1min       = NDROP_retime_1min.Var4';
NDROP_cloud_dz_retime_1min  = NDROP_retime_1min.Var5';
NDROP_Nd_retime_1min        = NDROP_retime_1min.Var6';
NDROP_Nd_retime_1min(TSI_CF_retime_1min<0.9) = NaN;
NDROP_base_type_retime_1min = NDROP_retime_1min.Var7';
NDROP_retime_5min = retime(NROP_timetable, EPCAPE_time_5min, 'mean');
NDROP_tauc_retime_5min      = NDROP_retime_5min.Var1';
NDROP_lwp_meas_retime_5min  = NDROP_retime_5min.Var2';
NDROP_lwp_meas_retime_5min(TSI_CF_retime_5min<0.9) = NaN;
NDROP_CTH_retime_5min       = NDROP_retime_5min.Var3';
NDROP_CBH_retime_5min       = NDROP_retime_5min.Var4';
NDROP_cloud_dz_retime_5min  = NDROP_retime_5min.Var5';
NDROP_Nd_retime_5min        = NDROP_retime_5min.Var6';
NDROP_Nd_retime_5min(TSI_CF_retime_5min<0.9) = NaN;
NDROP_base_type_retime_5min = NDROP_retime_5min.Var7';
NDROP_retime_1hr  = retime(NROP_timetable, EPCAPE_time_1hr, 'mean');
NDROP_tauc_retime_1hr      = NDROP_retime_1hr.Var1';
NDROP_lwp_meas_retime_1hr  = NDROP_retime_1hr.Var2';
NDROP_lwp_meas_retime_1hr(TSI_CF_retime_1hr<0.9) = NaN;
NDROP_CTH_retime_1hr       = NDROP_retime_1hr.Var3';
NDROP_CBH_retime_1hr       = NDROP_retime_1hr.Var4';
NDROP_cloud_dz_retime_1hr  = NDROP_retime_1hr.Var5';
NDROP_Nd_retime_1hr        = NDROP_retime_1hr.Var6';
NDROP_Nd_retime_1hr(TSI_CF_retime_1hr<0.9) = NaN;
NDROP_base_type_retime_1hr = NDROP_retime_1hr.Var7';
NDROP_retime_10min = retime(NROP_timetable, EPCAPE_time_10min, 'mean');
NDROP_tauc_retime_10min      = NDROP_retime_10min.Var1';
NDROP_lwp_meas_retime_10min  = NDROP_retime_10min.Var2';
NDROP_lwp_meas_retime_10min(TSI_CF_retime_10min<0.9) = NaN;
NDROP_CTH_retime_10min       = NDROP_retime_10min.Var3';
NDROP_CBH_retime_10min       = NDROP_retime_10min.Var4';
NDROP_cloud_dz_retime_10min  = NDROP_retime_10min.Var5';
NDROP_Nd_retime_10min        = NDROP_retime_10min.Var6';
NDROP_Nd_retime_10min(TSI_CF_retime_10min<0.9) = NaN;
NDROP_base_type_retime_10min = NDROP_retime_10min.Var7';
NDROP_retime_30min = retime(NROP_timetable, EPCAPE_time_30min, 'mean');
NDROP_tauc_retime_30min      = NDROP_retime_30min.Var1';
NDROP_lwp_meas_retime_30min  = NDROP_retime_30min.Var2';
NDROP_lwp_meas_retime_30min(TSI_CF_retime_30min<0.9) = NaN;
NDROP_CTH_retime_30min       = NDROP_retime_30min.Var3';
NDROP_CBH_retime_30min       = NDROP_retime_30min.Var4';
NDROP_cloud_dz_retime_30min  = NDROP_retime_30min.Var5';
NDROP_Nd_retime_30min        = NDROP_retime_30min.Var6';
NDROP_Nd_retime_30min(TSI_CF_retime_30min<0.9) = NaN;
NDROP_base_type_retime_30min = NDROP_retime_30min.Var7';
NDROP_retime_2hr  = retime(NROP_timetable, EPCAPE_time_2hr, 'mean');
NDROP_tauc_retime_2hr      = NDROP_retime_2hr.Var1';
NDROP_lwp_meas_retime_2hr  = NDROP_retime_2hr.Var2';
NDROP_lwp_meas_retime_2hr(TSI_CF_retime_2hr<0.9) = NaN;
NDROP_CTH_retime_2hr       = NDROP_retime_2hr.Var3';
NDROP_CBH_retime_2hr       = NDROP_retime_2hr.Var4';
NDROP_cloud_dz_retime_2hr  = NDROP_retime_2hr.Var5';
NDROP_Nd_retime_2hr        = NDROP_retime_2hr.Var6';
NDROP_Nd_retime_2hr(TSI_CF_retime_2hr<0.9) = NaN;
NDROP_base_type_retime_2hr = NDROP_retime_2hr.Var7';


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Pier CCN %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CCN_timetable = timetable(EPCAPE_time_30min', ...
                          Pier_CCN_corrected_30min',...
                          Pier_kappa_30min');
CCN_retime_1hr = retime(CCN_timetable, EPCAPE_time_1hr, 'mean');
Pier_CCN_corrected_retime_1hr   = CCN_retime_1hr.Var1';
Pier_kappa_retime_1hr           = CCN_retime_1hr.Var2';
CCN_retime_2hr = retime(CCN_timetable, EPCAPE_time_2hr, 'mean');
Pier_CCN_corrected_retime_2hr   = CCN_retime_2hr.Var1';
Pier_kappa_retime_2hr           = CCN_retime_2hr.Var2';

%%%%%%%%%%%%%%%%%%%%%%%%%%%% Soledad kappa %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Soeldad_kappa_timetable = timetable(EPCAPE_time_5min', ...
                                    Soledad_kappa_5min');
Soledad_kappa_retime_10min_tt   = retime(Soeldad_kappa_timetable, EPCAPE_time_10min, 'mean');
Soledad_kappa_retime_10min      = Soledad_kappa_retime_10min_tt.Var1';
Soledad_kappa_retime_15min_tt   = retime(Soeldad_kappa_timetable, EPCAPE_time_15min, 'mean');
Soledad_kappa_retime_15min      = Soledad_kappa_retime_15min_tt.Var1';
Soledad_kappa_retime_30min_tt   = retime(Soeldad_kappa_timetable, EPCAPE_time_30min, 'mean');
Soledad_kappa_retime_30min      = Soledad_kappa_retime_30min_tt.Var1';
Soledad_kappa_retime_1hr_tt     = retime(Soeldad_kappa_timetable, EPCAPE_time_1hr, 'mean');
Soledad_kappa_retime_1hr        = Soledad_kappa_retime_1hr_tt.Var1';
Soledad_kappa_retime_2hr_tt     = retime(Soeldad_kappa_timetable, EPCAPE_time_2hr, 'mean');
Soledad_kappa_retime_2hr        = Soledad_kappa_retime_2hr_tt.Var1';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% DL %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
DL_pier_timetable = timetable(datetime(DL_pier_time_10min', 'ConvertFrom', 'datenum'), ...
                              DL_pier_cbh_10min', ...
                              DL_pier_cbw25_10min',...
                              DL_pier_cbw50_10min',...
                              DL_pier_cbw75_10min',...
                              DL_pier_cbwvar_interp_10min',...
                              DL_pier_w25_10min',...
                              DL_pier_w50_10min',...
                              DL_pier_w75_10min');

% Downscale 10-min Pier DL data to 1 minutes (repetiton)
DL_pier_downscale_timetable_1min = retime(timetable(datetime(DL_pier_time_10min', 'ConvertFrom', 'datenum'), ...
                                         DL_pier_cbh_10min', ...
                                         DL_pier_cbw25_10min',...
                                         DL_pier_cbw50_10min',...
                                         DL_pier_cbw75_10min',...
                                         DL_pier_cbwvar_interp_10min',...
                                         DL_pier_w25_10min',...
                                         DL_pier_w50_10min',...
                                         DL_pier_w75_10min'),...
                                         'regular', ...
                                         'previous', ...
                                         'TimeStep', minutes(1));
DL_pier_downscale_retime_1min = retime(DL_pier_downscale_timetable_1min, EPCAPE_time_1min, 'mean');
DL_pier_cbh_downscale_1min           = DL_pier_downscale_retime_1min.Var1';
DL_pier_cbw25_downscale_1min         = DL_pier_downscale_retime_1min.Var2';
DL_pier_cbw50_downscale_1min         = DL_pier_downscale_retime_1min.Var3';
DL_pier_cbh75_downscale_1min         = DL_pier_downscale_retime_1min.Var4';
DL_pier_cbwvar_interp_downscale_1min = DL_pier_downscale_retime_1min.Var5';
DL_pier_w25_downscale_1min           = DL_pier_downscale_retime_1min.Var6';
DL_pier_w50_downscale_1min           = DL_pier_downscale_retime_1min.Var7';
DL_pier_w75_downscale_1min           = DL_pier_downscale_retime_1min.Var8';
% DL_pier_downscale_retime_5min = retime(DL_pier_downscale_timetable_1min, EPCAPE_time_5min, 'mean');
% DL_pier_cbh_downscale_5min           = DL_pier_downscale_retime_5min.Var1';
% DL_pier_cbw25_downscale_5min         = DL_pier_downscale_retime_5min.Var2';
% DL_pier_cbw50_downscale_5min         = DL_pier_downscale_retime_5min.Var3';
% DL_pier_cbw75_downscale_5min         = DL_pier_downscale_retime_5min.Var4';
% DL_pier_cbwvar_interp_downscale_5min = DL_pier_downscale_retime_5min.Var5';
% DL_pier_w25_downscale_5min           = DL_pier_downscale_retime_5min.Var6';
% DL_pier_w50_downscale_5min           = DL_pier_downscale_retime_5min.Var7';
% DL_pier_w75_downscale_5min           = DL_pier_downscale_retime_5min.Var8';
DL_pier_retime_1hr = retime(DL_pier_timetable, EPCAPE_time_1hr, 'mean');
DL_pier_cbh_retime_1hr           = DL_pier_retime_1hr.Var1';
DL_pier_cbw25_retime_1hr         = DL_pier_retime_1hr.Var2';
DL_pier_cbw50_retime_1hr         = DL_pier_retime_1hr.Var3';
DL_pier_cbw75_retime_1hr         = DL_pier_retime_1hr.Var4';
DL_pier_cbwvar_interp_retime_1hr = DL_pier_retime_1hr.Var5';
DL_pier_w25_retime_1hr           = DL_pier_retime_1hr.Var6';
DL_pier_w50_retime_1hr           = DL_pier_retime_1hr.Var7';
DL_pier_w75_retime_1hr           = DL_pier_retime_1hr.Var8';
DL_pier_retime_10min = retime(DL_pier_timetable, EPCAPE_time_10min, 'mean');
DL_pier_cbh_retime_10min           = DL_pier_retime_10min.Var1';
DL_pier_cbw25_retime_10min         = DL_pier_retime_10min.Var2';
DL_pier_cbw50_retime_10min         = DL_pier_retime_10min.Var3';
DL_pier_cbw75_retime_10min         = DL_pier_retime_10min.Var4';
DL_pier_cbwvar_interp_retime_10min = DL_pier_retime_10min.Var5';
DL_pier_w25_retime_10min           = DL_pier_retime_10min.Var6';
DL_pier_w50_retime_10min           = DL_pier_retime_10min.Var7';
DL_pier_w75_retime_10min           = DL_pier_retime_10min.Var8';
DL_pier_retime_30min = retime(DL_pier_timetable, EPCAPE_time_30min, 'mean');
DL_pier_cbh_retime_30min           = DL_pier_retime_30min.Var1';
DL_pier_cbw25_retime_30min         = DL_pier_retime_30min.Var2';
DL_pier_cbw50_retime_30min         = DL_pier_retime_30min.Var3';
DL_pier_cbw75_retime_30min         = DL_pier_retime_30min.Var4';
DL_pier_cbwvar_interp_retime_30min = DL_pier_retime_30min.Var5';
DL_pier_w25_retime_30min           = DL_pier_retime_30min.Var6';
DL_pier_w50_retime_30min           = DL_pier_retime_30min.Var7';
DL_pier_w75_retime_30min           = DL_pier_retime_30min.Var8';
DL_pier_retime_2hr = retime(DL_pier_timetable, EPCAPE_time_2hr, 'mean');
DL_pier_cbh_retime_2hr           = DL_pier_retime_2hr.Var1';
DL_pier_cbw25_retime_2hr         = DL_pier_retime_2hr.Var2';
DL_pier_cbw50_retime_2hr         = DL_pier_retime_2hr.Var3';
DL_pier_cbw75_retime_2hr         = DL_pier_retime_2hr.Var4';
DL_pier_cbwvar_interp_retime_2hr = DL_pier_retime_2hr.Var5';
DL_pier_w25_retime_2hr           = DL_pier_retime_2hr.Var6';
DL_pier_w50_retime_2hr           = DL_pier_retime_2hr.Var7';
DL_pier_w75_retime_2hr           = DL_pier_retime_2hr.Var8';


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% KAZR %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
KAZR_timetable = timetable(datetime(ARSCL_KAZR_time_6min', 'ConvertFrom', 'datenum'), ...
                           ARSCL_KAZR_Vd_filtered_6min');
KAZR_retime_1hr     = retime(KAZR_timetable, EPCAPE_time_1hr, 'mean');
KAZR_Vd_retime_1hr  = KAZR_retime_1hr.Var1';
KAZR_retime_10min    = retime(KAZR_timetable, EPCAPE_time_10min, 'mean');
KAZR_Vd_retime_10min = KAZR_retime_10min.Var1';
KAZR_retime_5min    = retime(KAZR_timetable, EPCAPE_time_5min, 'mean');
KAZR_Vd_retime_5min = KAZR_retime_5min.Var1';
KAZR_retime_30min    = retime(KAZR_timetable, EPCAPE_time_30min, 'mean');
KAZR_Vd_retime_30min = KAZR_retime_30min.Var1';
KAZR_retime_2hr     = retime(KAZR_timetable, EPCAPE_time_2hr, 'mean');
KAZR_Vd_retime_2hr  = KAZR_retime_2hr.Var1';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Pier Modes %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
PierModes_timetable = timetable(EPCAPE_time_5min',...
                                EPCAPE_Pier_ss_N_5min',...
                                EPCAPE_Pier_ss_diam_5min',...
                                EPCAPE_Pier_ss_gsd_5min',...
                                EPCAPE_Pier_acc_N_5min',...
                                EPCAPE_Pier_acc_diam_5min',...
                                EPCAPE_Pier_acc_gsd_5min',...
                                EPCAPE_Pier_ait_N_5min',...
                                EPCAPE_Pier_ait_diam_5min',...
                                EPCAPE_Pier_ait_gsd_5min');

PierModes_retime_1hr = retime(PierModes_timetable, EPCAPE_time_1hr, 'mean');
Pier_ss_N_retime_1hr     = PierModes_retime_1hr.Var1';
Pier_ss_diam_retime_1hr  = PierModes_retime_1hr.Var2';
Pier_ss_gsd_retime_1hr   = PierModes_retime_1hr.Var3';
Pier_acc_N_retime_1hr    = PierModes_retime_1hr.Var4';
Pier_acc_diam_retime_1hr = PierModes_retime_1hr.Var5';
Pier_acc_gsd_retime_1hr  = PierModes_retime_1hr.Var6';
Pier_ait_N_retime_1hr    = PierModes_retime_1hr.Var7';
Pier_ait_diam_retime_1hr = PierModes_retime_1hr.Var8';
Pier_ait_gsd_retime_1hr  = PierModes_retime_1hr.Var9';
PierModes_retime_10min = retime(PierModes_timetable, EPCAPE_time_10min, 'mean');
Pier_ss_N_retime_10min     = PierModes_retime_10min.Var1';
Pier_ss_diam_retime_10min  = PierModes_retime_10min.Var2';
Pier_ss_gsd_retime_10min   = PierModes_retime_10min.Var3';
Pier_ait_diam_retime_10min = PierModes_retime_10min.Var8';
Pier_ait_gsd_retime_10min  = PierModes_retime_10min.Var9';
PierModes_retime_2hr = retime(PierModes_timetable, EPCAPE_time_2hr, 'mean');
Pier_ss_N_retime_2hr     = PierModes_retime_2hr.Var1';
Pier_ss_diam_retime_2hr  = PierModes_retime_2hr.Var2';
Pier_ss_gsd_retime_2hr   = PierModes_retime_2hr.Var3';
Pier_acc_N_retime_2hr    = PierModes_retime_2hr.Var4';
Pier_acc_diam_retime_2hr = PierModes_retime_2hr.Var5';
Pier_acc_gsd_retime_2hr  = PierModes_retime_2hr.Var6';
Pier_ait_N_retime_2hr    = PierModes_retime_2hr.Var7';
Pier_ait_diam_retime_2hr = PierModes_retime_2hr.Var8';
Pier_ait_gsd_retime_2hr  = PierModes_retime_2hr.Var9';

%                   !!! Filter by bimodality !!!
Pier_bimodal_5min = find(EPCAPE_Pier_PNSD_clusters_5min == 2 | ...
                         EPCAPE_Pier_PNSD_clusters_5min == 3);
Pier_ss_N_Bi_5min     = NaN(1,length(EPCAPE_time_5min));
Pier_ss_diam_Bi_5min  = NaN(1,length(EPCAPE_time_5min));
Pier_ss_gsd_Bi_5min   = NaN(1,length(EPCAPE_time_5min));
Pier_acc_N_Bi_5min    = NaN(1,length(EPCAPE_time_5min));
Pier_acc_diam_Bi_5min = NaN(1,length(EPCAPE_time_5min));
Pier_acc_gsd_Bi_5min  = NaN(1,length(EPCAPE_time_5min));
Pier_ait_N_Bi_5min    = NaN(1,length(EPCAPE_time_5min));
Pier_ait_diam_Bi_5min = NaN(1,length(EPCAPE_time_5min));
Pier_ait_gsd_Bi_5min  = NaN(1,length(EPCAPE_time_5min));
Pier_DHM_Bi_5min      = NaN(1,length(EPCAPE_time_5min));

Pier_ss_N_Bi_5min(Pier_bimodal_5min)     = EPCAPE_Pier_ss_N_5min(Pier_bimodal_5min);
Pier_ss_diam_Bi_5min(Pier_bimodal_5min)  = EPCAPE_Pier_ss_diam_5min(Pier_bimodal_5min);
Pier_ss_gsd_Bi_5min(Pier_bimodal_5min)   = EPCAPE_Pier_ss_gsd_5min(Pier_bimodal_5min);
Pier_acc_N_Bi_5min(Pier_bimodal_5min)    = EPCAPE_Pier_acc_N_5min(Pier_bimodal_5min);
Pier_acc_diam_Bi_5min(Pier_bimodal_5min) = EPCAPE_Pier_acc_diam_5min(Pier_bimodal_5min);
Pier_acc_gsd_Bi_5min(Pier_bimodal_5min)  = EPCAPE_Pier_acc_gsd_5min(Pier_bimodal_5min);
Pier_ait_N_Bi_5min(Pier_bimodal_5min)    = EPCAPE_Pier_ait_N_5min(Pier_bimodal_5min);
Pier_ait_diam_Bi_5min(Pier_bimodal_5min) = EPCAPE_Pier_ait_diam_5min(Pier_bimodal_5min);
Pier_ait_gsd_Bi_5min(Pier_bimodal_5min)  = EPCAPE_Pier_ait_gsd_5min(Pier_bimodal_5min);
Pier_DHM_Bi_5min(Pier_bimodal_5min)      = EPCAPE_Pier_DHM_5min(Pier_bimodal_5min);

PierModes_Bi_timetable = timetable(EPCAPE_time_5min',...
                                   Pier_ss_N_Bi_5min',...
                                   Pier_ss_diam_Bi_5min',...
                                   Pier_ss_gsd_Bi_5min',...
                                   Pier_acc_N_Bi_5min',...
                                   Pier_acc_diam_Bi_5min',...
                                   Pier_acc_gsd_Bi_5min',...
                                   Pier_ait_N_Bi_5min',...
                                   Pier_ait_diam_Bi_5min',...
                                   Pier_ait_gsd_Bi_5min',...
                                   EPCAPE_Pier_PNSD_clusters_5min',...
                                   Pier_DHM_Bi_5min');
 
PierModes_Bi_retime_1hr      = retime(PierModes_Bi_timetable, EPCAPE_time_1hr, 'mean');
PierModes_Bi_retime_1hr_mode = retime(PierModes_Bi_timetable, EPCAPE_time_1hr, 'mode');
Pier_ss_N_Bi_retime_1hr     = PierModes_Bi_retime_1hr.Var1';
Pier_ss_diam_Bi_retime_1hr  = PierModes_Bi_retime_1hr.Var2';
Pier_ss_gsd_Bi_retime_1hr   = PierModes_Bi_retime_1hr.Var3';
Pier_acc_N_Bi_retime_1hr    = PierModes_Bi_retime_1hr.Var4';
Pier_acc_diam_Bi_retime_1hr = PierModes_Bi_retime_1hr.Var5';
Pier_acc_gsd_Bi_retime_1hr  = PierModes_Bi_retime_1hr.Var6';
Pier_ait_N_Bi_retime_1hr    = PierModes_Bi_retime_1hr.Var7';
Pier_ait_diam_Bi_retime_1hr = PierModes_Bi_retime_1hr.Var8';
Pier_ait_gsd_Bi_retime_1hr  = PierModes_Bi_retime_1hr.Var9';
Pier_DHM_Bi_retime_1hr      = PierModes_Bi_retime_1hr.Var11';
Pier_cluster_retime_1hr     = PierModes_Bi_retime_1hr_mode.Var10';

PierModes_Bi_retime_10min      = retime(PierModes_Bi_timetable, EPCAPE_time_10min, 'mean');
PierModes_Bi_retime_10min_mode = retime(PierModes_Bi_timetable, EPCAPE_time_10min, 'mode');
Pier_ss_N_Bi_retime_10min     = PierModes_Bi_retime_10min.Var1';
Pier_ss_diam_Bi_retime_10min  = PierModes_Bi_retime_10min.Var2';
Pier_ss_gsd_Bi_retime_10min   = PierModes_Bi_retime_10min.Var3';
Pier_acc_N_Bi_retime_10min    = PierModes_Bi_retime_10min.Var4';
Pier_acc_diam_Bi_retime_10min = PierModes_Bi_retime_10min.Var5';
Pier_acc_gsd_Bi_retime_10min  = PierModes_Bi_retime_10min.Var6';
Pier_ait_N_Bi_retime_10min    = PierModes_Bi_retime_10min.Var7';
Pier_ait_diam_Bi_retime_10min = PierModes_Bi_retime_10min.Var8';
Pier_ait_gsd_Bi_retime_10min  = PierModes_Bi_retime_10min.Var9';
Pier_DHM_Bi_retime_10min      = PierModes_Bi_retime_10min.Var11';
Pier_cluster_retime_10min     = PierModes_Bi_retime_10min_mode.Var10';

PierModes_Bi_retime_30min      = retime(PierModes_Bi_timetable, EPCAPE_time_30min, 'mean');
PierModes_Bi_retime_30min_mode = retime(PierModes_Bi_timetable, EPCAPE_time_30min, 'mode');
Pier_ss_N_Bi_retime_30min     = PierModes_Bi_retime_30min.Var1';
Pier_ss_diam_Bi_retime_30min  = PierModes_Bi_retime_30min.Var2';
Pier_ss_gsd_Bi_retime_30min   = PierModes_Bi_retime_30min.Var3';
Pier_acc_N_Bi_retime_30min    = PierModes_Bi_retime_30min.Var4';
Pier_acc_diam_Bi_retime_30min = PierModes_Bi_retime_30min.Var5';
Pier_acc_gsd_Bi_retime_30min  = PierModes_Bi_retime_30min.Var6';
Pier_ait_N_Bi_retime_30min    = PierModes_Bi_retime_30min.Var7';
Pier_ait_diam_Bi_retime_30min = PierModes_Bi_retime_30min.Var8';
Pier_ait_gsd_Bi_retime_30min  = PierModes_Bi_retime_30min.Var9';
Pier_DHM_Bi_retime_30min      = PierModes_Bi_retime_30min.Var11';
Pier_cluster_retime_30min     = PierModes_Bi_retime_30min_mode.Var10';

PierModes_Bi_retime_2hr      = retime(PierModes_Bi_timetable, EPCAPE_time_2hr, 'mean');
PierModes_Bi_retime_2hr_mode = retime(PierModes_Bi_timetable, EPCAPE_time_2hr, 'mode');
Pier_ss_N_Bi_retime_2hr     = PierModes_Bi_retime_2hr.Var1';
Pier_ss_diam_Bi_retime_2hr  = PierModes_Bi_retime_2hr.Var2';
Pier_ss_gsd_Bi_retime_2hr   = PierModes_Bi_retime_2hr.Var3';
Pier_acc_N_Bi_retime_2hr    = PierModes_Bi_retime_2hr.Var4';
Pier_acc_diam_Bi_retime_2hr = PierModes_Bi_retime_2hr.Var5';
Pier_acc_gsd_Bi_retime_2hr  = PierModes_Bi_retime_2hr.Var6';
Pier_ait_N_Bi_retime_2hr    = PierModes_Bi_retime_2hr.Var7';
Pier_ait_diam_Bi_retime_2hr = PierModes_Bi_retime_2hr.Var8';
Pier_ait_gsd_Bi_retime_2hr  = PierModes_Bi_retime_2hr.Var9';
Pier_DHM_Bi_retime_2hr      = PierModes_Bi_retime_2hr.Var11';
Pier_cluster_retime_2hr     = PierModes_Bi_retime_2hr_mode.Var10';

PierModes_Bi_retime_3hr      = retime(PierModes_Bi_timetable, EPCAPE_time_3hr, 'mean');
PierModes_Bi_retime_3hr_mode = retime(PierModes_Bi_timetable, EPCAPE_time_3hr, 'mode');
Pier_ss_N_Bi_retime_3hr       = PierModes_Bi_retime_3hr.Var1';
Pier_ss_diam_Bi_retime_3hr    = PierModes_Bi_retime_3hr.Var2';
Pier_ss_gsd_Bi_retime_3hr     = PierModes_Bi_retime_3hr.Var3';
Pier_acc_N_Bi_retime_3hr      = PierModes_Bi_retime_3hr.Var4';
Pier_acc_diam_Bi_retime_3hr   = PierModes_Bi_retime_3hr.Var5';
Pier_acc_gsd_Bi_retime_3hr    = PierModes_Bi_retime_3hr.Var6';
Pier_ait_N_Bi_retime_3hr      = PierModes_Bi_retime_3hr.Var7';
Pier_ait_diam_Bi_retime_3hr   = PierModes_Bi_retime_3hr.Var8';
Pier_ait_gsd_Bi_retime_3hr    = PierModes_Bi_retime_3hr.Var9';
Pier_DHM_Bi_retime_3hr        = PierModes_Bi_retime_3hr.Var11';
Pier_cluster_retime_3hr       = PierModes_Bi_retime_3hr_mode.Var10';


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Sonde %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sonde_timetable = timetable(datetime(interpsonde_time_5min', 'ConvertFrom', 'datenum'), ...
                           interpsonde_temp_5min',...
                           interpsonde_pres_5min');
sonde_retime_1hr = retime(sonde_timetable, EPCAPE_time_1hr, 'mean');
interpsonde_temp_retime_1hr = sonde_retime_1hr.Var1';
interpsonde_pres_retime_1hr = sonde_retime_1hr.Var2';
sonde_retime_2hr = retime(sonde_timetable, EPCAPE_time_2hr, 'mean');
interpsonde_temp_retime_2hr = sonde_retime_2hr.Var1';
interpsonde_pres_retime_2hr = sonde_retime_2hr.Var2';
sonde_retime_10min = retime(sonde_timetable, EPCAPE_time_10min, 'mean');
interpsonde_temp_retime_10min = sonde_retime_10min.Var1';
interpsonde_pres_retime_10min = sonde_retime_10min.Var2';
sonde_retime_5min = retime(sonde_timetable, EPCAPE_time_5min, 'mean');
interpsonde_temp_retime_5min = sonde_retime_5min.Var1';
interpsonde_pres_retime_5min = sonde_retime_5min.Var2';
sonde_retime_30min = retime(sonde_timetable, EPCAPE_time_30min, 'mean');
interpsonde_temp_retime_30min = sonde_retime_30min.Var1';
interpsonde_pres_retime_30min = sonde_retime_30min.Var2';


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Pier SMPS  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Pier_SMPS_timetable = timetable(datetime(Pier_SMPS_time_5min', 'ConvertFrom', 'datenum'), ...
                                Pier_SMPS_PNSD_5min', ...
                                Pier_SMPS_NSD_5min');
Pier_SMPS_retime_1hr = retime(Pier_SMPS_timetable, EPCAPE_time_1hr, 'mean');
Pier_SMPS_PNSD_retime_1hr = Pier_SMPS_retime_1hr.Var1';
Pier_SMPS_NSD_retime_1hr  = Pier_SMPS_retime_1hr.Var2';
Pier_SMPS_retime_2hr = retime(Pier_SMPS_timetable, EPCAPE_time_2hr, 'mean');
Pier_SMPS_PNSD_retime_2hr = Pier_SMPS_retime_2hr.Var1';
Pier_SMPS_NSD_retime_2hr  = Pier_SMPS_retime_2hr.Var2';
Pier_SMPS_retime_10min = retime(Pier_SMPS_timetable, EPCAPE_time_10min, 'mean');
Pier_SMPS_PNSD_retime_10min = Pier_SMPS_retime_10min.Var1';
Pier_SMPS_NSD_retime_10min  = Pier_SMPS_retime_10min.Var2';
Pier_SMPS_retime_5min = retime(Pier_SMPS_timetable, EPCAPE_time_5min, 'mean');
Pier_SMPS_PNSD_retime_5min = Pier_SMPS_retime_5min.Var1';
Pier_SMPS_NSD_retime_5min  = Pier_SMPS_retime_5min.Var2';
Pier_SMPS_retime_30min = retime(Pier_SMPS_timetable, EPCAPE_time_30min, 'mean');
Pier_SMPS_PNSD_retime_30min = Pier_SMPS_retime_30min.Var1';
Pier_SMPS_NSD_retime_30min  = Pier_SMPS_retime_30min.Var2';

%%%%%%%%%%%%%% Getting NHM from DHM and fitted modes (Pier) %%%%%%%%%%%%%%%
D_merged = D_merged;
dlogDp_merged = [];
for i = 1:length(D_merged)-1
    dlogDp_merged(i+1) = log10(D_merged(i+1)) - log10(D_merged(i));
end
dlogDp_merged(1) = dlogDp_merged(2);
Pier_FittedPNSD_Bi_retime_5min = NaN(length(D_merged), length(EPCAPE_time_5min));
Pier_FittedNSD_Bi_retime_5min  = NaN(length(D_merged), length(EPCAPE_time_5min));
Pier_NHM_Bi_retime_5min        = NaN(1, length(EPCAPE_time_5min));
for i = 1:length(EPCAPE_time_5min)

    if isnan(Pier_acc_N_Bi_5min(i))
    elseif isnan(Pier_DHM_Bi_5min(i))
    else
        Pier_FittedPNSD_Bi_retime_5min(:,i) = create_PSD(D_merged, ...
                                                         Pier_ss_N_Bi_5min(:,i), ...
                                                         Pier_ss_diam_Bi_5min(:,i), ...
                                                         Pier_ss_gsd_Bi_5min(:,i)) + ...
                                              create_PSD(D_merged, ...
                                                         Pier_acc_N_Bi_5min(:,i), ...
                                                         Pier_acc_diam_Bi_5min(:,i), ...
                                                         Pier_acc_gsd_Bi_5min(:,i)) + ...
                                              create_PSD(D_merged, ...
                                                         Pier_ait_N_Bi_5min(:,i), ...
                                                         Pier_ait_diam_Bi_5min(:,i), ...
                                                         Pier_ait_gsd_Bi_5min(:,i));

        Pier_FittedNSD_Bi_retime_5min(:,i) = Pier_FittedPNSD_Bi_retime_5min(:,i) .* dlogDp_merged';
        get_DHM_idx                        = find(D_merged  >= Pier_DHM_Bi_5min(i), 1, 'first');
        Pier_NHM_Bi_retime_5min(i)         = sum(Pier_FittedNSD_Bi_retime_5min(get_DHM_idx:end,i));
    end
    

end
PierFitted_timetable = timetable(EPCAPE_time_5min', ...
                                 Pier_FittedPNSD_Bi_retime_5min',...
                                 Pier_FittedNSD_Bi_retime_5min',...
                                 Pier_NHM_Bi_retime_5min');
PierFitted_retime_1hr = retime(PierFitted_timetable, EPCAPE_time_1hr, 'mean');
Pier_FittedPNSD_Bi_retime_1hr = PierFitted_retime_1hr.Var1';
Pier_FittedNSD_Bi_retime_1hr  = PierFitted_retime_1hr.Var2';
Pier_NHM_Bi_retime_1hr        = PierFitted_retime_1hr.Var3';
PierFitted_retime_10min = retime(PierFitted_timetable, EPCAPE_time_10min, 'mean');
Pier_FittedPNSD_Bi_retime_10min = PierFitted_retime_10min.Var1';
Pier_FittedNSD_Bi_retime_10min  = PierFitted_retime_10min.Var2';
Pier_NHM_Bi_retime_10min        = PierFitted_retime_10min.Var3';
PierFitted_retime_30min = retime(PierFitted_timetable, EPCAPE_time_30min, 'mean');
Pier_FittedPNSD_Bi_retime_30min = PierFitted_retime_30min.Var1';
Pier_FittedNSD_Bi_retime_30min  = PierFitted_retime_30min.Var2';
Pier_NHM_Bi_retime_30min        = PierFitted_retime_30min.Var3';
PierFitted_retime_2hr = retime(PierFitted_timetable, EPCAPE_time_2hr, 'mean');
Pier_FittedPNSD_Bi_retime_2hr = PierFitted_retime_2hr.Var1';
Pier_FittedNSD_Bi_retime_2hr  = PierFitted_retime_2hr.Var2';
Pier_NHM_Bi_retime_2hr        = PierFitted_retime_2hr.Var3';
PierFitted_retime_3hr = retime(PierFitted_timetable, EPCAPE_time_3hr, 'mean');
Pier_FittedPNSD_Bi_retime_3hr = PierFitted_retime_3hr.Var1';
Pier_FittedNSD_Bi_retime_3hr  = PierFitted_retime_3hr.Var2';
Pier_NHM_Bi_retime_3hr        = PierFitted_retime_3hr.Var3';

                    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FM120 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
FM_timetable    = timetable(datetime(FM120_time, 'ConvertFrom', 'datenum'), ...
                            FM120_DSD,...
                            FM120_Nd,... 
                            FM120_LWC);
FM_retime_5min = retime(FM_timetable, EPCAPE_time_5min,'mean');
FM120_DSD_retime_5min = FM_retime_5min.FM120_DSD';
FM120_Nd_retime_5min  = FM_retime_5min.FM120_Nd';
FM120_LWC_retime_5min = FM_retime_5min.FM120_LWC';
FM_retime_10min = retime(FM_timetable, EPCAPE_time_10min,'mean');
FM120_DSD_retime_10min = FM_retime_10min.FM120_DSD';
FM120_Nd_retime_10min  = FM_retime_10min.FM120_Nd';
FM120_LWC_retime_10min = FM_retime_10min.FM120_LWC';
FM_retime_1hr = retime(FM_timetable, EPCAPE_time_1hr,'mean');
FM120_DSD_retime_1hr = FM_retime_1hr.FM120_DSD';
FM120_Nd_retime_1hr  = FM_retime_1hr.FM120_Nd';
FM120_LWC_retime_1hr = FM_retime_1hr.FM120_LWC';
FM_retime_30min = retime(FM_timetable, EPCAPE_time_30min,'mean');
FM120_DSD_retime_30min = FM_retime_30min.FM120_DSD';
FM120_Nd_retime_30min  = FM_retime_30min.FM120_Nd';
FM120_LWC_retime_30min = FM_retime_30min.FM120_LWC';

FM_d_cut = 7; % diameter size cut (idx = 7; 9 microns)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SEMS CVI %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
SEMS_cvi_timetable = timetable(datetime(time_5min', 'ConvertFrom', 'datenum'), ...
                            SEMS_cloud_class_LWC001',...
                            SEMS_cloud_class_LWC005',...
                            SEMS_cloud_class_LWC010',...
                            SEMS_haze_class_LWC001',...
                            SEMS_haze_class_LWC005',...
                            SEMS_haze_class_LWC010');  
SEMS_cvi_retime_5min = retime(SEMS_cvi_timetable, EPCAPE_time_5min,'mean');
cloud_class_LWC001_retime_5min = SEMS_cvi_retime_5min.Var1';
cloud_class_LWC005_retime_5min = SEMS_cvi_retime_5min.Var2';
cloud_class_LWC010_retime_5min = SEMS_cvi_retime_5min.Var3';
haze_class_LWC001_retime_5min  = SEMS_cvi_retime_5min.Var4';
haze_class_LWC005_retime_5min  = SEMS_cvi_retime_5min.Var5';
haze_class_LWC010_retime_5min  = SEMS_cvi_retime_5min.Var6';
SEMS_cvi_retime_10min = retime(SEMS_cvi_timetable, EPCAPE_time_10min,'mean');
cloud_class_LWC001_retime_10min = SEMS_cvi_retime_10min.Var1';
cloud_class_LWC005_retime_10min = SEMS_cvi_retime_10min.Var2';
cloud_class_LWC010_retime_10min = SEMS_cvi_retime_10min.Var3';
haze_class_LWC001_retime_10min  = SEMS_cvi_retime_10min.Var4';
haze_class_LWC005_retime_10min  = SEMS_cvi_retime_10min.Var5';
haze_class_LWC010_retime_10min  = SEMS_cvi_retime_10min.Var6';
SEMS_cvi_retime_1hr = retime(SEMS_cvi_timetable, EPCAPE_time_1hr,'mean');
cloud_class_LWC001_retime_1hr = SEMS_cvi_retime_1hr.Var1';
cloud_class_LWC005_retime_1hr = SEMS_cvi_retime_1hr.Var2';
cloud_class_LWC010_retime_1hr = SEMS_cvi_retime_1hr.Var3';
haze_class_LWC001_retime_1hr  = SEMS_cvi_retime_1hr.Var4';
haze_class_LWC005_retime_1hr  = SEMS_cvi_retime_1hr.Var5';
haze_class_LWC010_retime_1hr  = SEMS_cvi_retime_1hr.Var6';
SEMS_cvi_retime_2hr = retime(SEMS_cvi_timetable, EPCAPE_time_2hr,'mean');
cloud_class_LWC001_retime_2hr = SEMS_cvi_retime_2hr.Var1';
cloud_class_LWC005_retime_2hr = SEMS_cvi_retime_2hr.Var2';
cloud_class_LWC010_retime_2hr = SEMS_cvi_retime_2hr.Var3';
haze_class_LWC001_retime_2hr  = SEMS_cvi_retime_2hr.Var4';
haze_class_LWC005_retime_2hr  = SEMS_cvi_retime_2hr.Var5';
haze_class_LWC010_retime_2hr  = SEMS_cvi_retime_2hr.Var6';
SEMS_cvi_retime_30min = retime(SEMS_cvi_timetable, EPCAPE_time_30min,'mean');
cloud_class_LWC001_retime_30min = SEMS_cvi_retime_30min.Var1';
cloud_class_LWC005_retime_30min = SEMS_cvi_retime_30min.Var2';
cloud_class_LWC010_retime_30min = SEMS_cvi_retime_30min.Var3';
haze_class_LWC001_retime_30min  = SEMS_cvi_retime_30min.Var4';
haze_class_LWC005_retime_30min  = SEMS_cvi_retime_30min.Var5';
haze_class_LWC010_retime_30min  = SEMS_cvi_retime_30min.Var6';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% ARMBE %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
ARMBE_timetable = timetable(datetime(ARMBE_time_1hr', 'ConvertFrom', 'datenum'), ...
                            ARMBE_tot_cld_KAZRMPL_1hr',...
                            ARMBE_CF_GOES_1hr'); 
ARMBE_retime_10min = retime(ARMBE_timetable, EPCAPE_time_10min, 'mean');
ARMBE_tot_cld_KAZRMPL_retime_10min = ARMBE_retime_10min.Var1';
ARMBE_CF_GOES_retime_10min         = ARMBE_retime_10min.Var2';
ARMBE_retime_1hr = retime(ARMBE_timetable, EPCAPE_time_1hr, 'mean');
ARMBE_tot_cld_KAZRMPL_retime_1hr = ARMBE_retime_1hr.Var1';
ARMBE_CF_GOES_retime_1hr         = ARMBE_retime_1hr.Var2';


%%%%%%%%%%%%%%%%%%%%% DL turbulence (SoledadCloud) %%%%%%%%%%%%%%%%%%%%%%%%
DL_pier_turb_SoledadCloud_timetable = timetable(EPCAPE_time_30min', ...
                                   DL_pier_sigma_w_SoledadCloud_30min', ...
                                   DL_pier_wstar_SoledadCloud_30min');
DL_pier_turb_SoledadCloud_retime_1hr = retime(DL_pier_turb_SoledadCloud_timetable, EPCAPE_time_1hr, 'mean');
DL_pier_sigma_w_SoledadCloud_retime_1hr  = DL_pier_turb_SoledadCloud_retime_1hr.Var1';
DL_pier_wstar_SoledadCloud_retime_1hr    = DL_pier_turb_SoledadCloud_retime_1hr.Var2';
DL_pier_turb_SoledadCloud_retime_2hr = retime(DL_pier_turb_SoledadCloud_timetable, EPCAPE_time_2hr, 'mean');
DL_pier_sigma_w_SoledadCloud_retime_2hr  = DL_pier_turb_SoledadCloud_retime_2hr.Var1';
DL_pier_wstar_SoledadCloud_retime_2hr    = DL_pier_turb_SoledadCloud_retime_2hr.Var2';


%%%%%%%%%%%%%%%%%%%%% DL turbulence (LowCloud) %%%%%%%%%%%%%%%%%%%%%%%%
DL_pier_turb_LowCloud_timetable = timetable(EPCAPE_time_30min', ...
                                   DL_pier_BelowCloud_TKE_mean_LowCloud_30min', ...
                                   DL_pier_sigma_w_LowCloud_30min',...
                                   DL_pier_wstar_LowCloud_30min');
DL_pier_turb_LowCloud_retime_1hr = retime(DL_pier_turb_LowCloud_timetable, EPCAPE_time_1hr, 'mean');
DL_pier_BelowCloud_TKE_mean_LowCloud_retime_1hr  = DL_pier_turb_LowCloud_retime_1hr.Var1';
DL_pier_sigma_w_LowCloud_retime_1hr              = DL_pier_turb_LowCloud_retime_1hr.Var2';
DL_pier_wstar_LowCloud_retime_1hr                = DL_pier_turb_LowCloud_retime_1hr.Var3';
DL_pier_turb_LowCloud_retime_2hr = retime(DL_pier_turb_LowCloud_timetable, EPCAPE_time_2hr, 'mean');
DL_pier_BelowCloud_TKE_mean_LowCloud_retime_2hr  = DL_pier_turb_LowCloud_retime_2hr.Var1';
DL_pier_sigma_w_LowCloud_retime_2hr              = DL_pier_turb_LowCloud_retime_2hr.Var2';
DL_pier_wstar_LowCloud_retime_2hr                = DL_pier_turb_LowCloud_retime_2hr.Var3';



%% Selecting Haze and Cloud Only (based on Soledad CVI)
close all; clc

% haze and cloud classifications
haze_class_5min  = haze_class_LWC001_retime_5min;
cloud_class_5min = cloud_class_LWC001_retime_5min;

cloud_class_30min = cloud_class_LWC001_retime_30min;
cloud_class_30min(cloud_class_30min<0.5)  = 0;
cloud_class_30min(cloud_class_30min>=0.5) = 1;
haze_class_30min = haze_class_LWC001_retime_30min;
haze_class_30min(haze_class_30min<0.5)  = 0;
haze_class_30min(haze_class_30min>=0.5) = 1;

cloud_class_1hr = cloud_class_LWC001_retime_1hr;
cloud_class_1hr(cloud_class_1hr<0.5)  = 0;
cloud_class_1hr(cloud_class_1hr>=0.5) = 1;
haze_class_1hr  = haze_class_LWC001_retime_1hr;
haze_class_1hr(haze_class_1hr<0.5)  = 0;
haze_class_1hr(haze_class_1hr>=0.5) = 1;


Pier_NCCN_cloud_1hr              = NaN(size(Pier_CCN_corrected_retime_1hr,1), length(EPCAPE_time_1hr));
FM120_DSD_cloud_5min             = NaN(length(FM120_d_mid), length(EPCAPE_time_5min));
FM120_Nd_cloud_5min              = NaN(1, length(EPCAPE_time_5min));
FM120_LWC_cloud_5min             = NaN(1, length(EPCAPE_time_5min));
NDROP_Nd_cloud_5min              = NaN(1, length(EPCAPE_time_5min));
NDROP_LWP_cloud_5min             = NaN(1, length(EPCAPE_time_5min));
NDROP_tauc_cloud_5min            = NaN(1, length(EPCAPE_time_5min));
NDROP_CTH_cloud_5min             = NaN(1, length(EPCAPE_time_5min));
NDROP_CBH_cloud_5min             = NaN(1, length(EPCAPE_time_5min));
NDROP_cloud_dz_cloud_5min        = NaN(1, length(EPCAPE_time_5min));
Pier_SMPS_PNSD_cloud_5min        = NaN(length(Pier_SMPS_d_mid), length(EPCAPE_time_5min));
Pier_SMPS_NSD_cloud_5min         = NaN(length(Pier_SMPS_d_mid), length(EPCAPE_time_5min));
Pier_kappa_cloud_30min           = NaN(1, length(EPCAPE_time_30min));
Pier_DHM_Bi_cloud_5min           = NaN(1, length(EPCAPE_time_5min));
Pier_NHM_Bi_cloud_5min           = NaN(1, length(EPCAPE_time_5min));
Pier_ss_N_Bi_cloud_5min          = NaN(1, length(EPCAPE_time_5min));
Pier_ss_diam_Bi_cloud_5min       = NaN(1, length(EPCAPE_time_5min));
Pier_ss_gsd_Bi_cloud_5min        = NaN(1, length(EPCAPE_time_5min));
Pier_acc_N_Bi_cloud_5min         = NaN(1, length(EPCAPE_time_5min));
Pier_acc_diam_Bi_cloud_5min      = NaN(1, length(EPCAPE_time_5min));
Pier_acc_gsd_Bi_cloud_5min       = NaN(1, length(EPCAPE_time_5min));
Pier_ait_N_Bi_cloud_5min         = NaN(1, length(EPCAPE_time_5min));
Pier_ait_diam_Bi_cloud_5min      = NaN(1, length(EPCAPE_time_5min));
Pier_ait_gsd_Bi_cloud_5min       = NaN(1, length(EPCAPE_time_5min));
interpsonde_temp_cloud_5min      = NaN(length(interpsonde_height), length(EPCAPE_time_5min));
interpsonde_pres_cloud_5min      = NaN(length(interpsonde_height), length(EPCAPE_time_5min));
DL_pier_cbh_cloud_30min          = NaN(1, length(EPCAPE_time_30min));
DL_pier_cbw25_cloud_30min        = NaN(1, length(EPCAPE_time_30min));
DL_pier_cbw50_cloud_30min        = NaN(1, length(EPCAPE_time_30min));
DL_pier_cbw75_cloud_30min        = NaN(1, length(EPCAPE_time_30min));
KAZR_Vd_cloud_30min              = NaN(length(ARSCL_KAZR_z), length(EPCAPE_time_30min));
DL_pier_w50_cloud_30min          = NaN(length(DL_pier_z), length(EPCAPE_time_30min));
DL_pier_sigma_w_SoledadCloud_cloud_30min      = NaN(1, length(EPCAPE_time_30min));
DL_pier_wstar_SoledadCloud_cloud_30min        = NaN(1, length(EPCAPE_time_30min));


Pier_NCCN_haze_1hr              = NaN(size(Pier_CCN_corrected_retime_1hr,1), length(EPCAPE_time_1hr));
FM120_DSD_haze_5min             = NaN(length(FM120_d_mid), length(EPCAPE_time_5min));
FM120_Nd_haze_5min              = NaN(1, length(EPCAPE_time_5min));
FM120_LWC_haze_5min             = NaN(1, length(EPCAPE_time_5min));
NDROP_Nd_haze_5min              = NaN(1, length(EPCAPE_time_5min));
NDROP_LWP_haze_5min             = NaN(1, length(EPCAPE_time_5min));
NDROP_tauc_haze_5min            = NaN(1, length(EPCAPE_time_5min));
NDROP_CTH_haze_5min             = NaN(1, length(EPCAPE_time_5min));
NDROP_CBH_haze_5min             = NaN(1, length(EPCAPE_time_5min));
NDROP_cloud_dz_haze_5min        = NaN(1, length(EPCAPE_time_5min));
Pier_SMPS_PNSD_haze_5min        = NaN(length(Pier_SMPS_d_mid), length(EPCAPE_time_5min));
Pier_SMPS_NSD_haze_5min         = NaN(length(Pier_SMPS_d_mid), length(EPCAPE_time_5min));
Pier_kappa_haze_30min           = NaN(1, length(EPCAPE_time_30min));
Pier_DHM_Bi_haze_5min           = NaN(1, length(EPCAPE_time_5min));
Pier_NHM_Bi_haze_5min           = NaN(1, length(EPCAPE_time_5min));
Pier_ss_N_Bi_haze_5min          = NaN(1, length(EPCAPE_time_5min));
Pier_ss_diam_Bi_haze_5min       = NaN(1, length(EPCAPE_time_5min));
Pier_ss_gsd_Bi_haze_5min        = NaN(1, length(EPCAPE_time_5min));
Pier_acc_N_Bi_haze_5min         = NaN(1, length(EPCAPE_time_5min));
Pier_acc_diam_Bi_haze_5min      = NaN(1, length(EPCAPE_time_5min));
Pier_acc_gsd_Bi_haze_5min       = NaN(1, length(EPCAPE_time_5min));
Pier_ait_N_Bi_haze_5min         = NaN(1, length(EPCAPE_time_5min));
Pier_ait_diam_Bi_haze_5min      = NaN(1, length(EPCAPE_time_5min));
Pier_ait_gsd_Bi_haze_5min       = NaN(1, length(EPCAPE_time_5min));
interpsonde_temp_haze_5min      = NaN(length(interpsonde_height), length(EPCAPE_time_5min));
interpsonde_pres_haze_5min      = NaN(length(interpsonde_height), length(EPCAPE_time_5min));
DL_pier_cbh_haze_30min          = NaN(1, length(EPCAPE_time_30min));
DL_pier_cbw25_haze_30min        = NaN(1, length(EPCAPE_time_30min));
DL_pier_cbw50_haze_30min        = NaN(1, length(EPCAPE_time_30min));
DL_pier_cbw75_haze_30min        = NaN(1, length(EPCAPE_time_30min));
KAZR_Vd_haze_30min              = NaN(length(ARSCL_KAZR_z), length(EPCAPE_time_30min));
DL_pier_w50_haze_10min          = NaN(length(DL_pier_z), length(EPCAPE_time_30min));
DL_pier_sigma_w_SoledadCloud_haze_30min      = NaN(1, length(EPCAPE_time_30min));
DL_pier_wstar_SoledadCloud_haze_30min        = NaN(1, length(EPCAPE_time_30min));


% only cloudy
Pier_NCCN_cloud_1hr(:,cloud_class_1hr==1)           = Pier_CCN_corrected_retime_1hr(:,cloud_class_1hr==1);
FM120_DSD_cloud_5min(:,cloud_class_5min==1)         = FM120_DSD_retime_5min(:,cloud_class_5min==1);
FM120_Nd_cloud_5min(:,cloud_class_5min==1)          = FM120_Nd_retime_5min(:,cloud_class_5min==1);
FM120_LWC_cloud_5min(:,cloud_class_5min==1)         = FM120_LWC_retime_5min(:,cloud_class_5min==1);
NDROP_Nd_cloud_5min(:,cloud_class_5min==1)          = NDROP_Nd_retime_5min(:,cloud_class_5min==1);
NDROP_LWP_cloud_5min(:,cloud_class_5min==1)         = NDROP_lwp_meas_retime_5min(:,cloud_class_5min==1);
NDROP_tauc_cloud_5min(:,cloud_class_5min==1)        = NDROP_tauc_retime_5min(:,cloud_class_5min==1);
NDROP_CTH_cloud_5min(:,cloud_class_5min==1)         = NDROP_CTH_retime_5min(:,cloud_class_5min==1);
NDROP_CBH_cloud_5min(:,cloud_class_5min==1)         = NDROP_CBH_retime_5min(:,cloud_class_5min==1);
NDROP_cloud_dz_cloud_5min(:,cloud_class_5min==1)    = NDROP_cloud_dz_retime_5min(:,cloud_class_5min==1);
Pier_SMPS_PNSD_cloud_5min(:,cloud_class_5min==1)    = Pier_SMPS_PNSD_retime_5min(:,cloud_class_5min==1);
Pier_SMPS_NSD_cloud_5min(:,cloud_class_5min==1)     = Pier_SMPS_NSD_retime_5min(:,cloud_class_5min==1);
Pier_kappa_cloud_30min(:,cloud_class_30min==1)      = Pier_kappa_30min(:,cloud_class_30min==1);
Pier_DHM_Bi_cloud_5min(:,cloud_class_5min==1)       = Pier_DHM_Bi_5min(:,cloud_class_5min==1);
Pier_NHM_Bi_cloud_5min(:,cloud_class_5min==1)       = Pier_NHM_Bi_retime_5min(:,cloud_class_5min==1);
Pier_ss_N_Bi_cloud_5min(:,cloud_class_5min==1)      = Pier_ss_N_Bi_5min(:,cloud_class_5min==1);
Pier_ss_diam_Bi_cloud_5min(:,cloud_class_5min==1)   = Pier_ss_diam_Bi_5min(:,cloud_class_5min==1);
Pier_ss_gsd_Bi_cloud_5min(:,cloud_class_5min==1)    = Pier_ss_gsd_Bi_5min(:,cloud_class_5min==1);
Pier_acc_N_Bi_cloud_5min(:,cloud_class_5min==1)     = Pier_acc_N_Bi_5min(:,cloud_class_5min==1);
Pier_acc_diam_Bi_cloud_5min(:,cloud_class_5min==1)  = Pier_acc_diam_Bi_5min(:,cloud_class_5min==1);
Pier_acc_gsd_Bi_cloud_5min(:,cloud_class_5min==1)   = Pier_acc_gsd_Bi_5min(:,cloud_class_5min==1);
Pier_ait_N_Bi_cloud_5min(:,cloud_class_5min==1)     = Pier_ait_N_Bi_5min(:,cloud_class_5min==1);
Pier_ait_diam_Bi_cloud_5min(:,cloud_class_5min==1)  = Pier_ait_diam_Bi_5min(:,cloud_class_5min==1);
Pier_ait_gsd_Bi_cloud_5min(:,cloud_class_5min==1)   = Pier_ait_gsd_Bi_5min(:,cloud_class_5min==1);
interpsonde_temp_cloud_5min(:,cloud_class_5min==1)  = interpsonde_temp_retime_5min(:,cloud_class_5min==1);
interpsonde_pres_cloud_5min(:,cloud_class_5min==1)  = interpsonde_pres_retime_5min(:,cloud_class_5min==1);
DL_pier_cbh_cloud_30min(:,cloud_class_30min==1)     = DL_pier_cbh_retime_30min(:,cloud_class_30min==1);
DL_pier_cbw25_cloud_30min(:,cloud_class_30min==1)   = DL_pier_cbw25_retime_30min(:,cloud_class_30min==1);
DL_pier_cbw50_cloud_30min(:,cloud_class_30min==1)   = DL_pier_cbw50_retime_30min(:,cloud_class_30min==1);
DL_pier_cbw75_cloud_30min(:,cloud_class_30min==1)   = DL_pier_cbw75_retime_30min(:,cloud_class_30min==1);
KAZR_Vd_cloud_30min(:,cloud_class_30min==1)         = KAZR_Vd_retime_30min(:,cloud_class_30min==1);
DL_pier_w50_cloud_30min(:,cloud_class_30min==1)     = DL_pier_w50_retime_30min(:,cloud_class_30min==1);      
DL_pier_sigma_w_SoledadCloud_cloud_30min(:,cloud_class_30min==1) = DL_pier_sigma_w_SoledadCloud_30min(:,cloud_class_30min==1);
DL_pier_wstar_SoledadCloud_cloud_30min(:,cloud_class_30min==1)   = DL_pier_wstar_SoledadCloud_30min(:,cloud_class_30min==1);


% only hazy
Pier_NCCN_haze_1hr(:,haze_class_1hr==1)           = Pier_CCN_corrected_retime_1hr(:,haze_class_1hr==1);
FM120_DSD_haze_5min(:,haze_class_5min==1)         = FM120_DSD_retime_5min(:,haze_class_5min==1);
FM120_Nd_haze_5min(:,haze_class_5min==1)          = FM120_Nd_retime_5min(:,haze_class_5min==1);
FM120_LWC_haze_5min(:,haze_class_5min==1)         = FM120_LWC_retime_5min(:,haze_class_5min==1);
NDROP_Nd_haze_5min(:,haze_class_5min==1)          = NDROP_Nd_retime_5min(:,haze_class_5min==1);
NDROP_LWP_haze_5min(:,haze_class_5min==1)         = NDROP_lwp_meas_retime_5min(:,haze_class_5min==1);
NDROP_tauc_haze_5min(:,haze_class_5min==1)        = NDROP_tauc_retime_5min(:,haze_class_5min==1);
NDROP_CTH_haze_5min(:,haze_class_5min==1)         = NDROP_CTH_retime_5min(:,haze_class_5min==1);
NDROP_CBH_haze_5min(:,haze_class_5min==1)         = NDROP_CBH_retime_5min(:,haze_class_5min==1);
NDROP_cloud_dz_haze_5min(:,haze_class_5min==1)    = NDROP_cloud_dz_retime_5min(:,haze_class_5min==1);
Pier_SMPS_PNSD_haze_5min(:,haze_class_5min==1)    = Pier_SMPS_PNSD_retime_5min(:,haze_class_5min==1);
Pier_SMPS_NSD_haze_5min(:,haze_class_5min==1)     = Pier_SMPS_NSD_retime_5min(:,haze_class_5min==1);
Pier_kappa_haze_30min(:,haze_class_30min==1)      = Pier_kappa_30min(:,haze_class_30min==1);
Pier_DHM_Bi_haze_5min(:,haze_class_5min==1)       = Pier_DHM_Bi_5min(:,haze_class_5min==1);
Pier_NHM_Bi_haze_5min(:,haze_class_5min==1)       = Pier_NHM_Bi_retime_5min(:,haze_class_5min==1);
Pier_ss_N_Bi_haze_5min(:,haze_class_5min==1)      = Pier_ss_N_Bi_5min(:,haze_class_5min==1);
Pier_ss_diam_Bi_haze_5min(:,haze_class_5min==1)   = Pier_ss_diam_Bi_5min(:,haze_class_5min==1);
Pier_ss_gsd_Bi_haze_5min(:,haze_class_5min==1)    = Pier_ss_gsd_Bi_5min(:,haze_class_5min==1);
Pier_acc_N_Bi_haze_5min(:,haze_class_5min==1)     = Pier_acc_N_Bi_5min(:,haze_class_5min==1);
Pier_acc_diam_Bi_haze_5min(:,haze_class_5min==1)  = Pier_acc_diam_Bi_5min(:,haze_class_5min==1);
Pier_acc_gsd_Bi_haze_5min(:,haze_class_5min==1)   = Pier_acc_gsd_Bi_5min(:,haze_class_5min==1);
Pier_ait_N_Bi_haze_5min(:,haze_class_5min==1)     = Pier_ait_N_Bi_5min(:,haze_class_5min==1);
Pier_ait_diam_Bi_haze_5min(:,haze_class_5min==1)  = Pier_ait_diam_Bi_5min(:,haze_class_5min==1);
Pier_ait_gsd_Bi_haze_5min(:,haze_class_5min==1)   = Pier_ait_gsd_Bi_5min(:,haze_class_5min==1);
interpsonde_temp_haze_5min(:,haze_class_5min==1)  = interpsonde_temp_retime_5min(:,haze_class_5min==1);
interpsonde_pres_haze_5min(:,haze_class_5min==1)  = interpsonde_pres_retime_5min(:,haze_class_5min==1);
DL_pier_cbh_haze_30min(:,haze_class_30min==1)     = DL_pier_cbh_retime_30min(:,haze_class_30min==1);
DL_pier_cbw25_haze_30min(:,haze_class_30min==1)   = DL_pier_cbw25_retime_30min(:,haze_class_30min==1);
DL_pier_cbw50_haze_30min(:,haze_class_30min==1)   = DL_pier_cbw50_retime_30min(:,haze_class_30min==1);
DL_pier_cbw75_haze_30min(:,haze_class_30min==1)   = DL_pier_cbw75_retime_30min(:,haze_class_30min==1);
KAZR_Vd_haze_30min(:,haze_class_30min==1)         = KAZR_Vd_retime_30min(:,haze_class_30min==1);
DL_pier_w50_haze_30min(:,haze_class_30min==1)     = DL_pier_w50_retime_30min(:,haze_class_30min==1);      
DL_pier_sigma_w_SoledadCloud_haze_30min(:,haze_class_30min==1) = DL_pier_sigma_w_SoledadCloud_30min(:,haze_class_30min==1);
DL_pier_wstar_SoledadCloud_haze_30min(:,haze_class_30min==1)   = DL_pier_wstar_SoledadCloud_30min(:,haze_class_30min==1);

%% Calculate Coupling 


% Dong et al. (2015), Jones et al. (2011)
diff_WilliamsLCL_ARSCLcbh = abs(LCL_retime_1min - ARSCL_cloud_base_retime_1min);
CoupledCloud_D15 = find(diff_WilliamsLCL_ARSCLcbh <= 150);


%% Determining Daytime Low Cloud Events
close all; clc

%%% Defined Criteria (OLD) %%%
% (1) overcast (>0.9 cloud fraction)
% (2) "low" (cloud top height < 3 km)
% (2a) DL needs to show CBH < 3km
% (3) single layer (if Nd retrieved, then a single-layer cloud)
% will be daytime by default (TSI and NDROP)

% Defined Criteria (NEW) %%%
% (1) single-layer (using ARSCL/NDROP VAP base_type == 1)
% (2) "low" (cloud top height < 3 km)
% (2a) DL needs to show CBH < 3 km

% criteria (1-minute data)
LowCloud_CF  = 0.9; % cloud fraction
LowCloud_CTH = 3000; % top height

% identify criteria
% LowCloud_CF_idx     = find(TSI_CF_retime_1min >= LowCloud_CF);
LowCloud_CTH_idx    = find(NDROP_CTH_retime_1min < LowCloud_CTH);
% LowCloud_CBH_idx2    = find(DL_pier_cbh_downscale_1min < LowCloud_CTH);
LowCloud_CBH_idx    = find(ARSCL_cloud_base_retime_1min < LowCloud_CTH);
% LowCloud_1Layer_idx = find(~isnan(NDROP_Nd_retime_1min)==1);
LowCloud_1Layer_idx = find(NDROP_base_type_retime_1min==1);

% intersect to find commonality
% LowCloud_idx = intersect(intersect(intersect(LowCloud_CF_idx, LowCloud_CTH_idx), LowCloud_CBH_idx), LowCloud_1Layer_idx);
% LowCloud_idx = intersect(intersect(LowCloud_1Layer_idx, LowCloud_CTH_idx), LowCloud_CBH_idx);
LowCloud_idx = intersect(intersect(intersect(LowCloud_1Layer_idx, LowCloud_CTH_idx), LowCloud_CBH_idx), CoupledCloud_D15);

% creates Boolean class vector (1=cloud, 0=no cloud)
LowCloud_class_1min = zeros(1,length(EPCAPE_time_1min));
LowCloud_class_1min(LowCloud_idx) = 1;

%%%%%%%%%%%%%%%%%%% average to different times %%%%%%%%%%%%%%%%%%%%%%%%%%%%
LowCloud_class_timetable = timetable(EPCAPE_time_1min', ...
                                     LowCloud_class_1min');
LowCloud_class_retime_2hr   = retime(LowCloud_class_timetable, EPCAPE_time_2hr, 'mean');
LowCloud_class_retime_1hr   = retime(LowCloud_class_timetable, EPCAPE_time_1hr, 'mean');
LowCloud_class_retime_10min = retime(LowCloud_class_timetable, EPCAPE_time_10min, 'mean');
LowCloud_class_retime_30min = retime(LowCloud_class_timetable, EPCAPE_time_30min, 'mean');
LowCloud_class_retime_5min  = retime(LowCloud_class_timetable, EPCAPE_time_5min, 'mean');
LowCloud_class_2hr_r   = LowCloud_class_retime_2hr.Var1';
LowCloud_class_1hr_r   = LowCloud_class_retime_1hr.Var1';
LowCloud_class_10min_r = LowCloud_class_retime_10min.Var1';
LowCloud_class_30min_r = LowCloud_class_retime_30min.Var1';
LowCloud_class_5min_r = LowCloud_class_retime_5min.Var1';

% threshold of reasonable amount of cloud occurrence
LowCloud_time_thresh_2hr   = 60/120; % minute fraction in 2 hours
LowCloud_time_thresh_1hr   = 30/60; % minute fraction in an hour
LowCloud_time_thresh_10min = 5/10; % minute fraction in 10 min
LowCloud_time_thresh_30min = 15/30; % minute fraction in 30 min
LowCloud_time_thresh_5min  = 2.5/5; % minute fraction in 5 min

% create Boolean class vector for 1 hour (remove periods of not so low
% cloudy) using criteria above
LowCloud_class_2hr   = zeros(1,length(EPCAPE_time_2hr));
LowCloud_class_1hr   = zeros(1,length(EPCAPE_time_1hr));
LowCloud_class_10min = zeros(1,length(EPCAPE_time_10min));
LowCloud_class_30min = zeros(1,length(EPCAPE_time_30min));
LowCloud_class_5min  = zeros(1,length(EPCAPE_time_5min));
LowCloud_class_2hr(LowCloud_class_2hr_r>=LowCloud_time_thresh_2hr)       = 1;
LowCloud_class_1hr(LowCloud_class_1hr_r>=LowCloud_time_thresh_1hr)       = 1;
LowCloud_class_10min(LowCloud_class_10min_r>=LowCloud_time_thresh_10min) = 1;
LowCloud_class_30min(LowCloud_class_30min_r>=LowCloud_time_thresh_30min) = 1;
LowCloud_class_5min(LowCloud_class_5min_r>=LowCloud_time_thresh_5min)   = 1;



%% Get KAZR and DL data only for Low Cloud periods

DL_pier_cbh_LowCloud_10min   = NaN(1,length(EPCAPE_time_10min));
DL_pier_cbw25_LowCloud_10min = NaN(1,length(EPCAPE_time_10min));
DL_pier_cbw50_LowCloud_10min = NaN(1,length(EPCAPE_time_10min));
DL_pier_cbw75_LowCloud_10min = NaN(1,length(EPCAPE_time_10min));
KAZR_Vd_LowCloud_10min       = NaN(length(ARSCL_KAZR_z),length(EPCAPE_time_10min));

DL_pier_cbh_LowCloud_10min(LowCloud_class_10min==1)   = DL_pier_cbh_retime_10min(LowCloud_class_10min==1);
DL_pier_cbw25_LowCloud_10min(LowCloud_class_10min==1) = DL_pier_cbw25_retime_10min(LowCloud_class_10min==1);
DL_pier_cbw50_LowCloud_10min(LowCloud_class_10min==1) = DL_pier_cbw50_retime_10min(LowCloud_class_10min==1);
DL_pier_cbw75_LowCloud_10min(LowCloud_class_10min==1) = DL_pier_cbw75_retime_10min(LowCloud_class_10min==1);
KAZR_Vd_LowCloud_10min(:,LowCloud_class_10min==1)     = KAZR_Vd_retime_10min(:,LowCloud_class_10min==1);


%% Supersaturation Retrieval - Low Cloud Events (1 hr)
close all; clc

% empty vectors/matrices for filling
seff_CCN_NDROP_LowCloud_1hr                   = NaN(1,length(EPCAPE_time_1hr));
seff_CCN_NDROP_flag_LowCloud_1hr              = NaN(1,length(EPCAPE_time_1hr));
NCCN_test_cloud_out_LowCloud_1hr              = NaN(length(CCN_supersat_pier),length(EPCAPE_time_1hr));
NCCN_spectra_cloud_out_LowCloud_1hr           = NaN(length(CCN_supersat_pier),length(EPCAPE_time_1hr));
NDROP_cloud_out_LowCloud_1hr                  = NaN(1,length(EPCAPE_time_1hr));
CCN_supersat_pier_extrap_low_out_LowCloud_1hr = NaN(length(CCN_supersat_pier)+1,length(EPCAPE_time_1hr));
CCN_supersat_pier_extrap_hi_out_LowCloud_1hr  = NaN(length(CCN_supersat_pier)+2,length(EPCAPE_time_1hr));
NCCN_extrap_low_out_LowCloud_1hr              = NaN(length(CCN_supersat_pier)+1,length(EPCAPE_time_1hr));
NCCN_extrap_hi_out_LowCloud_1hr               = NaN(length(CCN_supersat_pier)+2,length(EPCAPE_time_1hr));
seff_NHM_CCN_LowCloud_1hr                     = NaN(1,length(EPCAPE_time_1hr));
seff_NHM_CCN_flag_LowCloud_1hr                = NaN(1,length(EPCAPE_time_1hr));

% cloud indices
clouds_1hr = find(LowCloud_class_1hr==1);


for i = 1:length(clouds_1hr)

    % get index of cloud
    get_cloud = clouds_1hr(i);

    % get cloud data
    Pier_kappa_cloud_get            = Pier_kappa_retime_1hr(get_cloud);
    CCN_cloud_get                   = Pier_CCN_corrected_retime_1hr(:,get_cloud);
    Nd_cloud_get                    = NDROP_Nd_retime_1hr(get_cloud);
    Pier_DHM_cloud_get              = Pier_DHM_Bi_retime_1hr(get_cloud);
    Pier_NHM_cloud_get              = Pier_NHM_Bi_retime_1hr(get_cloud);
    

    % set flags to zero initially
    seff_CCN_NDROP_flag_r = 0.00;
    seff_NHM_CCN_flag_r   = 0.00;

    % Check how much data available in each spectra
    NCCN_check = sum(isnan(CCN_cloud_get));

    %%%%%%%% CHECKING NCCN DATA, interpolating if needed %%%%%%%%%%
    if NCCN_check > 4 % 80+% data is missing, cannot be used for retrieval
        NCCN_test_cloud = NaN(length(CCN_supersat_pier),1);

        seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0.10;
        seff_NHM_CCN_flag_r   = seff_NHM_CCN_flag_r + 0.10;

    elseif NCCN_check > 0 && NCCN_check < 5 % <80% data missing (must interpolate)
        % interpolate over missing values
        get_CCN_for_interp = CCN_cloud_get;
        get_CCN_for_interp(isnan(get_CCN_for_interp)) = interp1(CCN_supersat_pier(~isnan(get_CCN_for_interp)), ...
                                                                get_CCN_for_interp(~isnan(get_CCN_for_interp)), ...
                                                                CCN_supersat_pier(isnan(get_CCN_for_interp)), ...
                                                                'linear', 'extrap');
        NCCN_test_cloud = get_CCN_for_interp;
        replace_negs_idx = find(NCCN_test_cloud<0);
        for r = 1:length(replace_negs_idx)
            NCCN_test_cloud(replace_negs_idx(r)) = rand(1,1); % zero-out negative  (or make really small)
        end
        seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0.11;
        seff_NHM_CCN_flag_r   = seff_NHM_CCN_flag_r + 0.11;

    else % no data missing (don't need to interpolate)
        NCCN_test_cloud = CCN_cloud_get;

        seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0.0;
        seff_NHM_CCN_flag_r   = seff_NHM_CCN_flag_r + 0.0;

    end % IF: checks amount of NCCN data in each spectra


    %%%%%%%%%%%%%%% Compute Extrapolated CCN Spectra %%%%%%%%%%%%%%%%%%
    CCN_supersat_pier_extrap_low = [0; CCN_supersat_pier'];
    CCN_supersat_pier_extrap_hi  = [CCN_supersat_pier'; 1.1'; 1.2'];
    NCCN_extrap_low              = [0; NCCN_test_cloud];
    NCCN_extrap_hi               = [NCCN_test_cloud; NaN; NaN];

    if all(isnan(NCCN_test_cloud))
    else    
        % compute exptrapolated NCCN (low)
        NCCN_add_low_interp = NCCN_extrap_low;
        NCCN_add_low_interp(isnan(NCCN_add_low_interp)) = interp1(CCN_supersat_pier_extrap_low(~isnan(NCCN_add_low_interp)), ...
                                                                  NCCN_add_low_interp(~isnan(NCCN_add_low_interp)), ...
                                                                  CCN_supersat_pier_extrap_low(isnan(NCCN_add_low_interp)), ...
                                                                  'linear', 'extrap'); 
        NCCN_extrap_low = NCCN_add_low_interp;

        % compute exptrapolated NCCN (high)
        NCCN_add_high_interp = NCCN_extrap_hi;
        NCCN_add_high_interp(isnan(NCCN_add_high_interp)) = interp1(CCN_supersat_pier_extrap_hi(~isnan(NCCN_add_high_interp)), ...
                                                                    NCCN_add_high_interp(~isnan(NCCN_add_high_interp)), ...
                                                                    CCN_supersat_pier_extrap_hi(isnan(NCCN_add_high_interp)), ...
                                                                    'linear', 'extrap'); 
        NCCN_extrap_hi = NCCN_add_high_interp;
    end % IF: check if there are CCN data to do extrapolations
    


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% NDROP & CCN %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
    if isnan(Nd_cloud_get) % no NDROP data available
        seff_CCN_NDROP_r      = NaN;
        seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 1;

    elseif all(isnan(NCCN_test_cloud)) % no CCN data available
        seff_CCN_NDROP_r      = NaN; 
        seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 2;

    elseif Nd_cloud_get < NCCN_test_cloud(1) % lower than CCN limit
        seff_CCN_NDROP_r = interp1(NCCN_extrap_low, ...
                                   CCN_supersat_pier_extrap_low, ...
                                   Nd_cloud_get, ...
                                   'linear', 'extrap');
        if seff_CCN_NDROP_r < 0
            seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 3.001;
        elseif seff_CCN_NDROP_r > 1.2
            seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 3.002;
        else
            seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 3;
        end

    elseif Nd_cloud_get > NCCN_test_cloud(end) % higher than CCN limit
        seff_CCN_NDROP_r = interp1(NCCN_extrap_hi, ...
                                   CCN_supersat_pier_extrap_hi, ...
                                   Nd_cloud_get, ...
                                   'linear', 'extrap');

        if seff_CCN_NDROP_r < 0
            seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 4.001;
        elseif seff_CCN_NDROP_r > 1.2
            seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 4.002;
        else
            seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 4;
        end

    else % within CCN limits
        seff_CCN_NDROP_r = interp1(NCCN_test_cloud, ...
                                   CCN_supersat_pier, ...
                                   Nd_cloud_get, ...
                                  'linear', 'extrap');

        seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0;

        if seff_CCN_NDROP_r < 0
            seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0.001;
        elseif seff_CCN_NDROP_r > 1.2
            seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0.002;
        else
            seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0;
        end

    end % IF: CCN+FM supersaturation conditions



   % save data
   seff_CCN_NDROP_LowCloud_1hr(get_cloud)      = seff_CCN_NDROP_r;
   seff_CCN_NDROP_flag_LowCloud_1hr(get_cloud) = round(seff_CCN_NDROP_flag_r,3);

   %%%%%%%%%%%%%%%%%% SAVE DATA USED FOR RETRIEVAL %%%%%%%%%%%%%%%%%%%%%%%%
   NCCN_test_cloud_out_LowCloud_1hr(:,get_cloud)              = NCCN_test_cloud;
   NCCN_spectra_cloud_out_LowCloud_1hr(:,get_cloud)           = CCN_cloud_get;
   NDROP_cloud_out_LowCloud_1hr(get_cloud)                    = Nd_cloud_get;
   CCN_supersat_pier_extrap_low_out_LowCloud_1hr(:,get_cloud) = CCN_supersat_pier_extrap_low;
   CCN_supersat_pier_extrap_hi_out_LowCloud_1hr(:,get_cloud)  = CCN_supersat_pier_extrap_hi;
   NCCN_extrap_low_out_LowCloud_1hr(:,get_cloud)              = NCCN_extrap_low;
   NCCN_extrap_hi_out_LowCloud_1hr(:,get_cloud)               = NCCN_extrap_hi;
 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%% Hoppel Minimum Number & CCN Supersaturation %%%%%%%%%%%%%%


    if isnan(Pier_NHM_cloud_get) % no NHM data available
        seff_NHM_CCN_r      = NaN;
        seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 1;

    elseif all(isnan(NCCN_test_cloud)) % no CCN data available
        seff_NHM_CCN_r      = NaN; 
        seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 2;

    elseif Pier_NHM_cloud_get < NCCN_test_cloud(1) % lower than CCN limit
        seff_NHM_CCN_r = interp1(NCCN_extrap_low, ...
                                 CCN_supersat_pier_extrap_low, ...
                                 Pier_NHM_cloud_get, ...
                                 'linear', 'extrap');
        if seff_NHM_CCN_r < 0
            seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 3.001;
        elseif seff_NHM_CCN_r > 1.2
            seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 3.002;
        else
            seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 3;
        end

    elseif Pier_NHM_cloud_get > NCCN_test_cloud(end) % higher than CCN limit
        seff_NHM_CCN_r = interp1(NCCN_extrap_hi, ...
                                 CCN_supersat_pier_extrap_hi, ...
                                 Pier_NHM_cloud_get, ...
                                 'linear', 'extrap');

        if seff_NHM_CCN_r < 0
            seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 4.001;
        elseif seff_NHM_CCN_r > 1.2
            seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 4.002;
        else
            seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 4;
        end

    else % within CCN limits
        seff_NHM_CCN_r = interp1(NCCN_test_cloud, ...
                                 CCN_supersat_pier, ...
                                 Pier_NHM_cloud_get, ...
                                 'linear', 'extrap');

        seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 0;

        if seff_NHM_CCN_r < 0
            seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 0.001;
        elseif seff_NHM_CCN_r > 1.2
            seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 0.002;
        else
            seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 0;
        end

    end % IF: NHM+CCN supersaturation conditions


   % save data
   seff_NHM_CCN_LowCloud_1hr(get_cloud)      = seff_NHM_CCN_r;
   seff_NHM_CCN_flag_LowCloud_1hr(get_cloud) = round(seff_NHM_CCN_flag_r,3);


end % FOR: looping through cloud events



%% Supersaturation Retrieval - Low Cloud Events (30 min)
close all; clc

% empty vectors/matrices for filling
smax_ARG00_DL_LowCloud_30min                    = NaN(1,length(EPCAPE_time_30min));
smax_ARG00_AitAcc_DL_LowCloud_30min             = NaN(1,length(EPCAPE_time_30min));
smax_ARG00_DL_flag_LowCloud_30min               = NaN(1,length(EPCAPE_time_30min));
smax_ARG00_AitAcc_DL_flag_LowCloud_30min        = NaN(1,length(EPCAPE_time_30min));
smax_ARG00_KAZR_LowCloud_30min                  = NaN(1,length(EPCAPE_time_30min));
smax_ARG00_AitAcc_KAZR_LowCloud_30min           = NaN(1,length(EPCAPE_time_30min));
smax_ARG00_KAZR_flag_LowCloud_30min             = NaN(1,length(EPCAPE_time_30min));
smax_ARG00_AitAcc_KAZR_flag_LowCloud_30min      = NaN(1,length(EPCAPE_time_30min));
seff_DHM_kappa_LowCloud_30min                   = NaN(1,length(EPCAPE_time_5min));
seff_DHM_kappa_flag_LowCloud_30min              = NaN(1,length(EPCAPE_time_5min));
seff_Wang25_LowCloud_30min                      = NaN(1,length(EPCAPE_time_5min));
seff_Wang25_flag_LowCloud_30min                 = NaN(1,length(EPCAPE_time_5min));
smax_ARG00_sigma_w_LowCloud_30min               = NaN(1,length(EPCAPE_time_5min));
smax_ARG00_AitAcc_sigma_w_LowCloud_30min        = NaN(1,length(EPCAPE_time_5min));
smax_ARG00_sigma_w_flag_LowCloud_30min          = NaN(1,length(EPCAPE_time_5min));
smax_ARG00_AitAcc_sigma_w_flag_LowCloud_30min   = NaN(1,length(EPCAPE_time_5min));    
smax_ARG00_wstar_LowCloud_30min                 = NaN(1,length(EPCAPE_time_5min));
smax_ARG00_AitAcc_wstar_LowCloud_30min          = NaN(1,length(EPCAPE_time_5min));
smax_ARG00_wstar_flag_LowCloud_30min            = NaN(1,length(EPCAPE_time_5min));
smax_ARG00_AitAcc_wstar_flag_LowCloud_30min     = NaN(1,length(EPCAPE_time_5min));


% cloud indices
clouds_30min = find(LowCloud_class_30min==1);


for i = 1:length(clouds_30min)

    % get index of cloud
    get_cloud = clouds_30min(i);

    % get cloud data
    Pier_kappa_cloud_get            = Pier_kappa_30min(get_cloud);
    Pier_ss_N_cloud_get             = Pier_ss_N_Bi_retime_30min(get_cloud);
    Pier_ss_diam_cloud_get          = Pier_ss_diam_Bi_retime_10min(get_cloud);
    Pier_ss_gsd_cloud_get           = Pier_ss_gsd_Bi_retime_30min(get_cloud);
    Pier_acc_N_cloud_get            = Pier_acc_N_Bi_retime_30min(get_cloud);
    Pier_acc_diam_cloud_get         = Pier_acc_diam_Bi_retime_30min(get_cloud);
    Pier_acc_gsd_cloud_get          = Pier_acc_gsd_Bi_retime_30min(get_cloud);
    Pier_ait_N_cloud_get            = Pier_ait_N_Bi_retime_30min(get_cloud);
    Pier_ait_diam_cloud_get         = Pier_ait_diam_Bi_retime_30min(get_cloud);
    Pier_ait_gsd_cloud_get          = Pier_ait_gsd_Bi_retime_30min(get_cloud);   
    interpsonde_temp_cloud_get      = interpsonde_temp_retime_30min(:,get_cloud);
    interpsonde_pres_cloud_get      = interpsonde_pres_retime_30min(:,get_cloud);
    DL_pier_cbh_cloud_get           = DL_pier_cbh_retime_30min(get_cloud);
    DL_pier_cbw25_cloud_get         = DL_pier_cbw25_retime_30min(get_cloud);
    DL_pier_cbw50_cloud_get         = DL_pier_cbw50_retime_30min(get_cloud);
    DL_pier_cbw75_cloud_get         = DL_pier_cbw75_retime_30min(get_cloud);
    DL_pier_cbwvar_interp_cloud_get = DL_pier_cbwvar_interp_retime_30min(get_cloud);
    DL_pier_w25_cloud_get           = DL_pier_w25_retime_30min(:,get_cloud);
    DL_pier_w50_cloud_get           = DL_pier_w50_retime_30min(:,get_cloud);
    DL_pier_w75_cloud_get           = DL_pier_w75_retime_30min(:,get_cloud);
    DL_pier_sigma_w_cloud_get       = DL_pier_sigma_w_LowCloud_30min(:,get_cloud);
    DL_pier_wstar_cloud_get         = DL_pier_wstar_LowCloud_30min(:,get_cloud);
    KAZR_Vd_cloud_get               = KAZR_Vd_retime_30min(:,get_cloud);    
    Nd_cloud_get                    = NDROP_Nd_retime_30min(get_cloud);
    Pier_DHM_cloud_get              = Pier_DHM_Bi_retime_30min(get_cloud);
    Pier_NHM_cloud_get              = Pier_NHM_Bi_retime_30min(get_cloud);
    Pier_SMPS_NSD_cloud_get         = Pier_SMPS_NSD_retime_30min(:,get_cloud);
    FM120_DSD_cloud_get             = FM120_DSD_retime_30min(:,get_cloud);
    


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%% Abdul-Razzak and Ghan (2000) %%%%%%%%%%%%%%%%%%%%%%%
 
    % volume-weighted coarse-mode kappa
    kappa_sea_salt = 1.1; % (Zieger et al., 2017)
    kappa_dust     = 0.03; % (Koehler et al., 2009)
    f_sea_salt     = 0.75;
    f_dust         = 0.25;
    rho_sea_salt   = 2.15; % (Zieger et al., 2017)  
    rho_dust       = 2.6; % (Berta)       
    eps_ss         = (f_sea_salt ./ rho_sea_salt) ./ ...
                     ((f_sea_salt ./ rho_sea_salt) + (f_dust ./ rho_dust));
    eps_dust       = (f_dust ./ rho_dust) ./ ...
                     ((f_sea_salt ./ rho_sea_salt) + (f_dust ./ rho_dust));
    kappa_SeaSalt_Dust_mix = (kappa_sea_salt .* eps_ss) + ...
                             (kappa_dust .* eps_dust);    
    coarse_mode_kappa = kappa_SeaSalt_Dust_mix; 


    % setting up inputs
    mode1_param = [Pier_ss_N_cloud_get * 1e6, ...
                   Pier_ss_diam_cloud_get * 1e-6, ...
                   Pier_ss_gsd_cloud_get, ...
                   coarse_mode_kappa]; 
   mode2_param = [Pier_acc_N_cloud_get * 1e6, ...
                   Pier_acc_diam_cloud_get * 1e-6, ...
                   Pier_acc_gsd_cloud_get, ...
                   Pier_kappa_cloud_get];
    mode3_param = [Pier_ait_N_cloud_get * 1e6, ...
                   Pier_ait_diam_cloud_get * 1e-6, ...
                   Pier_ait_gsd_cloud_get, ...
                   Pier_kappa_cloud_get]; % assumes same kappa as acc mode
    updraft_DL          = DL_pier_cbw50_cloud_get;
    updraft_sigma_w_DL  = DL_pier_sigma_w_cloud_get; % standard deviation of sub-cloud updrafts
    updraft_wstar_DL    = DL_pier_wstar_cloud_get; % characteristic velocity (Fountoukis et al., 2007)
    updraft_KAZR        = interp1(ARSCL_KAZR_z, ...
                           KAZR_Vd_cloud_get,...
                           DL_pier_cbh_cloud_get); % interpolate to cloud base
    T_cloud             = interp1(interpsonde_height, ...
                          interpsonde_temp_cloud_get, ...
                          DL_pier_cbh_cloud_get); % interpolate to cloud base
    P_cloud             = interp1(interpsonde_height, ...
                          interpsonde_pres_cloud_get, ...
                          DL_pier_cbh_cloud_get); % interpolate to cloud base
    cloud_thermo = [T_cloud+273.15, P_cloud*100];


    % check if any data point missing
    ARG00_DL_missing_data       = sum([sum(isnan(mode2_param)),...
                                  isnan(updraft_DL),...
                                  sum(isnan(cloud_thermo))]);
    ARG00_sigma_w_missing_data  = sum([sum(isnan(mode2_param)),...
                                  isnan(updraft_sigma_w_DL),...
                                  sum(isnan(cloud_thermo))]);
    ARG00_wstar_missing_data    = sum([sum(isnan(mode2_param)),...
                                  isnan(updraft_wstar_DL),...
                                  sum(isnan(cloud_thermo))]);  
    ARG00_KAZR_missing_data     = sum([sum(isnan(mode2_param)),...
                                  isnan(updraft_KAZR),...
                                  sum(isnan(cloud_thermo))]);
                    

    %%%%%%%%%%%%%%%% DL %%%%%%%%%%%%%%%%%%%%%%%%
    if ARG00_DL_missing_data > 0 % data missing

        smax_ARG00_DL_r             = NaN;
        smax_ARG00_AitAcc_DL_r      = NaN;
        Nd_ARG00_DL_r               = NaN;
        Nd_ARG00_AitAcc_DL_r        = NaN;
        Dact_ARG00_DL_r             = NaN(1,3);
        Dact_ARG00_AitAcc_DL_r      = NaN(1,3);
        smax_ARG00_DL_flag_r        = 1.000;
        smax_ARG00_AitAcc_DL_flag_r = 1.000;

    elseif updraft_DL < 0 % negative updraft (cannot solve)

        smax_ARG00_DL_r             = NaN;
        smax_ARG00_AitAcc_DL_r      = NaN;
        Nd_ARG00_DL_r               = NaN;
        Nd_ARG00_AitAcc_DL_r        = NaN;
        Dact_ARG00_DL_r             = NaN(1,3);
        Dact_ARG00_AitAcc_DL_r      = NaN(1,3);
        smax_ARG00_DL_flag_r        = 2.000;
        smax_ARG00_AitAcc_DL_flag_r = 2.000;

     elseif updraft_DL == 0 % zero updraft (cannot solve)

        smax_ARG00_DL_r             = NaN;
        smax_ARG00_AitAcc_DL_r      = NaN;
        Nd_ARG00_DL_r               = NaN;
        Nd_ARG00_AitAcc_DL_r        = NaN;
        Dact_ARG00_DL_r             = NaN(1,3);
        Dact_ARG00_AitAcc_DL_r      = NaN(1,3);
        smax_ARG00_DL_flag_r        = 3.000;
        smax_ARG00_AitAcc_DL_flag_r = 3.000;  

    else
        % solve for supersaturation
        [smax_ARG00_DL_r, ...
         Dact_ARG00_DL_r, ...
         Nact_ARG00_DL_r] = ParcelActivation_ARG2000_v3(mode1_param, ...
                                                       mode2_param, ...
                                                       mode3_param, ...
                                                       updraft_DL, ...
                                                       cloud_thermo);
        [smax_ARG00_AitAcc_DL_r, ...
         Dact_ARG00_AitAcc_DL_r, ...
         Nact_ARG00_AitAcc_DL_r] = ParcelActivation_ARG2000_v3([NaN NaN NaN NaN], ...
                                                              mode2_param, ...
                                                              mode3_param, ...
                                                              updraft_DL, ...
                                                              cloud_thermo);

        Nd_ARG00_DL_r        = nansum(Nact_ARG00_DL_r);
        Nd_ARG00_AitAcc_DL_r = nansum(Nact_ARG00_AitAcc_DL_r);

        smax_ARG00_DL_flag_r        = 0.000;
        smax_ARG00_AitAcc_DL_flag_r = 0.000;

    end % IF: check data 


    %%%%%%%%%%%%%%%% sigma_w from DL %%%%%%%%%%%%%%%%%%%%%%%%
    if ARG00_sigma_w_missing_data > 0 % data missing

        smax_ARG00_sigma_w_r             = NaN;
        smax_ARG00_AitAcc_sigma_w_r      = NaN;
        Nd_ARG00_sigma_w_r               = NaN;
        Nd_ARG00_AitAcc_sigma_w_r        = NaN;
        Dact_ARG00_sigma_w_r             = NaN(1,3);
        Dact_ARG00_AitAcc_sigma_w_r      = NaN(1,3);
        smax_ARG00_sigma_w_flag_r        = 1.000;
        smax_ARG00_AitAcc_sigma_w_flag_r = 1.000;

    elseif updraft_sigma_w_DL < 0 % negative updraft (cannot solve)

        smax_ARG00_sigma_w_r             = NaN;
        smax_ARG00_AitAcc_sigma_w_r      = NaN;
        Nd_ARG00_sigma_w_r               = NaN;
        Nd_ARG00_AitAcc_sigma_w_r        = NaN;
        Dact_ARG00_sigma_w_r             = NaN(1,3);
        Dact_ARG00_AitAcc_sigma_w_r      = NaN(1,3);
        smax_ARG00_sigma_w_flag_r        = 2.000;
        smax_ARG00_AitAcc_sigma_w_flag_r = 2.000;

     elseif updraft_sigma_w_DL == 0 % zero updraft (cannot solve)

        smax_ARG00_sigma_w_r             = NaN;
        smax_ARG00_AitAcc_sigma_w_r      = NaN;
        Nd_ARG00_sigma_w_r               = NaN;
        Nd_ARG00_AitAcc_sigma_w_r        = NaN;
        Dact_ARG00_sigma_w_r             = NaN(1,3);
        Dact_ARG00_AitAcc_sigma_w_r      = NaN(1,3);
        smax_ARG00_sigma_w_flag_r        = 3.000;
        smax_ARG00_AitAcc_sigma_w_flag_r = 3.000;  

    else
        % solve for supersaturation
        [smax_ARG00_sigma_w_r, ...
         Dact_ARG00_sigma_w_r, ...
         Nact_ARG00_sigma_w_r] = ParcelActivation_ARG2000_v3(mode1_param, ...
                                                           mode2_param, ...
                                                           mode3_param, ...
                                                           updraft_sigma_w_DL, ...
                                                           cloud_thermo);
        [smax_ARG00_AitAcc_sigma_w_r, ...
         Dact_ARG00_AitAcc_sigma_w_r, ...
         Nact_ARG00_AitAcc_sigma_w_r] = ParcelActivation_ARG2000_v3([NaN NaN NaN NaN], ...
                                                                  mode2_param, ...
                                                                  mode3_param, ...
                                                                  updraft_sigma_w_DL, ...
                                                                  cloud_thermo);
        Nd_ARG00_sigma_w_r        = nansum(Nact_ARG00_sigma_w_r);
        Nd_ARG00_AitAcc_sigma_w_r = nansum(Nact_ARG00_AitAcc_sigma_w_r);

        smax_ARG00_sigma_w_flag_r        = 0.000;
        smax_ARG00_AitAcc_sigma_w_flag_r = 0.000;

    end % IF: check data 


    %%%%%%%%%%%%%%%% wstar from DL %%%%%%%%%%%%%%%%%%%%%%%%
    if ARG00_wstar_missing_data > 0 % data missing

        smax_ARG00_wstar_r             = NaN;
        smax_ARG00_AitAcc_wstar_r      = NaN;
        Nd_ARG00_wstar_r               = NaN;
        Nd_ARG00_AitAcc_wstar_r        = NaN;
        Dact_ARG00_wstar_r             = NaN(1,3);
        Dact_ARG00_AitAcc_wstar_r      = NaN(1,3);
        smax_ARG00_wstar_flag_r        = 1.000;
        smax_ARG00_AitAcc_wstar_flag_r = 1.000;

    elseif updraft_wstar_DL < 0 % negative updraft (cannot solve)

        smax_ARG00_wstar_r             = NaN;
        smax_ARG00_AitAcc_wstar_r      = NaN;
        Nd_ARG00_wstar_r               = NaN;
        Nd_ARG00_AitAcc_wstar_r        = NaN;
        Dact_ARG00_wstar_r             = NaN(1,3);
        Dact_ARG00_AitAcc_wstar_r      = NaN(1,3);
        smax_ARG00_wstar_flag_r        = 2.000;
        smax_ARG00_AitAcc_wstar_flag_r = 2.000;

     elseif updraft_wstar_DL == 0 % zero updraft (cannot solve)

        smax_ARG00_wstar_r             = NaN;
        smax_ARG00_AitAcc_wstar_r      = NaN;
        Nd_ARG00_wstar_r               = NaN;
        Nd_ARG00_AitAcc_wstar_r        = NaN;
        Dact_ARG00_wstar_r             = NaN(1,3);
        Dact_ARG00_AitAcc_wstar_r      = NaN(1,3);
        smax_ARG00_wstar_flag_r        = 3.000;
        smax_ARG00_AitAcc_wstar_flag_r = 3.000;  

    else
        % solve for supersaturation
        [smax_ARG00_wstar_r, ...
         Dact_ARG00_wstar_r, ...
         Nact_ARG00_wstar_r] = ParcelActivation_ARG2000_v3(mode1_param, ...
                                                         mode2_param, ...
                                                         mode3_param, ...
                                                         updraft_wstar_DL, ...
                                                         cloud_thermo);
        [smax_ARG00_AitAcc_wstar_r, ...
         Dact_ARG00_AitAcc_wstar_r, ...
         Nact_ARG00_AitAcc_wstar_r] = ParcelActivation_ARG2000_v3([NaN NaN NaN NaN], ...
                                                                mode2_param, ...
                                                                mode3_param, ...
                                                                updraft_wstar_DL, ...
                                                                cloud_thermo);

        Nd_ARG00_wstar_r        = nansum(Nact_ARG00_wstar_r);
        Nd_ARG00_AitAcc_wstar_r = nansum(Nact_ARG00_AitAcc_wstar_r);

        smax_ARG00_wstar_flag_r        = 0.000;
        smax_ARG00_AitAcc_wstar_flag_r = 0.000;

    end % IF: check data 



    %%%%%%%%%%%%%%%% KAZR %%%%%%%%%%%%%%%%%%%%%%%%
    if ARG00_KAZR_missing_data > 0 % data missing

        smax_ARG00_KAZR_r             = NaN;
        smax_ARG00_AitAcc_KAZR_r      = NaN;
        smax_ARG00_KAZR_flag_r        = 1.000;
        smax_ARG00_AitAcc_KAZR_flag_r = 1.000;

    elseif updraft_KAZR < 0 % negative updraft (cannot solve)

        smax_ARG00_KAZR_r             = NaN;
        smax_ARG00_AitAcc_KAZR_r      = NaN;        
        smax_ARG00_KAZR_flag_r        = 2.000;
        smax_ARG00_AitAcc_KAZR_flag_r = 2.000;

    elseif updraft_KAZR == 0 % zero updraft (cannot solve)

        smax_ARG00_KAZR_r             = NaN;
        smax_ARG00_AitAcc_KAZR_r      = NaN;        
        smax_ARG00_KAZR_flag_r        = 2.000;
        smax_ARG00_AitAcc_KAZR_flag_r = 2.000;

    else
        % solve for supersaturation
        smax_ARG00_KAZR_r = ParcelActivation_ARG2000_v3(mode1_param, ...
                                                        mode2_param, ...
                                                        mode3_param, ...
                                                        updraft_KAZR, ...
                                                        cloud_thermo);

        smax_ARG00_AitAcc_KAZR_r = ParcelActivation_ARG2000_v3([NaN NaN NaN NaN], ...
                                                               mode2_param, ...
                                                               mode3_param, ...
                                                               updraft_KAZR, ...
                                                               cloud_thermo);

        smax_ARG00_KAZR_flag_r        = 0.000;
        smax_ARG00_AitAcc_KAZR_flag_r = 0.000;

    end % IF: check data  


   % save data
   smax_ARG00_DL_LowCloud_30min(get_cloud)                      = smax_ARG00_DL_r;
   smax_ARG00_AitAcc_DL_LowCloud_30min(get_cloud)               = smax_ARG00_AitAcc_DL_r;
   smax_ARG00_DL_flag_LowCloud_30min(get_cloud)                 = smax_ARG00_DL_flag_r;
   smax_ARG00_AitAcc_DL_flag_LowCloud_30min(get_cloud)          = smax_ARG00_AitAcc_DL_flag_r;
   smax_ARG00_KAZR_LowCloud_30min(get_cloud)                    = smax_ARG00_KAZR_r;
   smax_ARG00_AitAcc_KAZR_LowCloud_30min(get_cloud)             = smax_ARG00_AitAcc_KAZR_r;
   smax_ARG00_KAZR_flag_LowCloud_30min(get_cloud)               = smax_ARG00_KAZR_flag_r;
   smax_ARG00_AitAcc_KAZR_flag_LowCloud_30min(get_cloud)        = smax_ARG00_AitAcc_KAZR_flag_r;
   smax_ARG00_sigma_w_LowCloud_30min(get_cloud)                 = smax_ARG00_sigma_w_r;
   smax_ARG00_AitAcc_sigma_w_LowCloud_30min(get_cloud)          = smax_ARG00_AitAcc_sigma_w_r;
   smax_ARG00_sigma_w_flag_LowCloud_30min(get_cloud)            = smax_ARG00_sigma_w_flag_r;
   smax_ARG00_AitAcc_sigma_w_flag_LowCloud_30min(get_cloud)     = smax_ARG00_AitAcc_sigma_w_flag_r;     
   smax_ARG00_wstar_LowCloud_30min(get_cloud)                   = smax_ARG00_wstar_r;
   smax_ARG00_AitAcc_wstar_LowCloud_30min(get_cloud)            = smax_ARG00_AitAcc_wstar_r;
   smax_ARG00_wstar_flag_LowCloud_30min(get_cloud)              = smax_ARG00_wstar_flag_r;
   smax_ARG00_AitAcc_wstar_flag_LowCloud_30min(get_cloud)       = smax_ARG00_AitAcc_wstar_flag_r;
   

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%% Hoppel Minimum Diameter & Kappa (Pier)  %%%%%%%%%%%%%%%%%%

   if isnan(Pier_DHM_cloud_get)
       seff_DHM_kappa_r      = NaN;
       seff_DHM_kappa_flag_r = 1.0;
   elseif isnan(Pier_kappa_cloud_get)
       seff_DHM_kappa_r      = NaN;
       seff_DHM_kappa_flag_r = 1.0;
   else
       seff_DHM_kappa_r = kappakohler(NaN, ...
                                      Pier_DHM_cloud_get, ...
                                      Pier_kappa_cloud_get, ...
                                      1);
       seff_DHM_kappa_flag_r = 0.0;
       if seff_DHM_kappa_r < 0
           seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0.001;
       elseif seff_DHM_kappa_r > 1.2
           seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0.002;
        else
           seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0;
        end
   end

   % concatenate data
   seff_DHM_kappa_LowCloud_30min(get_cloud)      = seff_DHM_kappa_r;
   seff_DHM_kappa_flag_LowCloud_30min(get_cloud) = round(seff_DHM_kappa_flag_r,3);



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%% Dry PNSD & FM120 (Wang et al., 2025) %%%%%%%%%%%%%%%%%%%%%

    % intialize flag to zero
    seff_Wang25_flag_r = 0.0;

    % kappa-Kohler constants (Seinfeld & Pandis, 2016)
    sig = 0.0728;       % surface tension of pure water (N/m^2)
    Mw  = 18 * (1e-3);  % molecular weight of water (kg/mol)
    R   = 8.314;        % universal gas constant (J/mol/K)
    rho = 1e3;          % density of water (kg/m^3)
    T   = 298.15;       % abs olute temperature (K)        
    A   = ( (4 * sig * Mw) / (rho * R * T) ); % A term consolidation


    % if all(isnan(Pier_SMPS_NSD_cloud_get),'all') || isnan(Pier_kappa_cloud_get) % || all(isnan(FM_DSD_TE_haze_get_5min),'all')
    % 
    %     seff_Wang25_r = NaN;
    %     seff_Wang25_flag_r = 10.000;
    % 
    % else
        % flip the dry PNSD diameter and convert to meters
        Dd = flip(Pier_SMPS_d_mid) ./ (1e6);

        % create empty matrices for filling
        SMPS_int = NaN(length(Pier_SMPS_d_mid), 1);
        Dc       = NaN(length(Pier_SMPS_d_mid), 1);

        % loop through each SMPS diameter
        for SMPSloop = 1:length(Pier_SMPS_d_mid)-1

            % integrate from largest diameter downwards
            SMPS_int(SMPSloop,:) = nansum(Pier_SMPS_NSD_cloud_get(end-SMPSloop:end,:),1);

            % EQ. (10) Wang et al. (2025)
            Dc(SMPSloop,:) = sqrt((3 .* Pier_kappa_cloud_get .* (Dd(SMPSloop).^(3))) ./ A) .* (1e6);

        end    
        SMPS_int(SMPS_int==0) = -999; % remove where sum results in a zero value


        % empty matrices to be filled (if conditions met)
        Dc_FMidx                = NaN(size(Dc,1), 1);
        FM_int                  = NaN(size(Dc,1), 1);
        AeroInt_NdInt_diff      = NaN(size(Dc,1), 1);
        AeroInt_Nd_diff         = NaN(size(Dc,1), 1);
        AeroInt_NdInt_match     = NaN(size(Dc,1), 1);
        % AeroInt_Nd_match        = NaN(1, size(Dc_5min,2));
        % AeroInt_Nd_Dc           = NaN(1, size(Dc_5min,2));
        % AeroInt_Nd_Ddc          = NaN(1, size(Dc_5min,2));
        % seff_Wang25_5min_r      = NaN(1, size(Dc_5min,2));
        % seff_Wang25_flag_5min_r = NaN(1, size(Dc_5min,2));


        for Dcloop = 1:size(Dc,1) % loops through Dd/Dc diamters

            % calculate difference between integrated SMPS
            % (AeroInt) and total Nd
            AeroInt_Nd_diff(Dcloop) = abs(SMPS_int(Dcloop) - Nd_cloud_get);

            if all(isnan(FM120_DSD_cloud_get))

            else
                % find closest FM diameter match
                findDcidx = find(Dc(Dcloop) >= FM120_d_mid, 1, 'last')+1; 

                if isempty(findDcidx) % doesn't find matching diameter
                    FM_int(Dcloop) = NaN;

                elseif findDcidx > length(FM120_d_mid) % identified index outside of FM diameter range
                    FM_int(Dcloop) = NaN;

                % elseif findDcidx < FM_d_cut % less than theoretical CVI cut
                %     FM_int(Dcloop, :) = NaN;

                else
                    Dc_FMidx(Dcloop) = findDcidx; % grab what the diameter index is 

                    % integrate (really sum because dN) DSD from Dc
                    % to end of distribution
                    FM_int(Dcloop) = nansum(FM120_DSD_cloud_get(Dc_FMidx(Dcloop):end));

                    % calculate difference between integrated SMPS
                    % (AeroInt) and integrated Nd (NdInt)
                    AeroInt_NdInt_diff(Dcloop) = abs(SMPS_int(Dcloop) - FM_int(Dcloop));

                end % IF: diameter find index

            end % IF: check if there is a FM DSD

        end % FOR: looping through Dd/Dc diameters


        % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % %%% Added this line because sometimes the whole
        % %%% vector is zeros for AeroInt_NdInt_diff. %%%%%%%
        % AeroInt_NdInt_diff(isnan(AeroInt_NdInt_diff(:,min5loop)),min5loop) = -999;
        % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


        % % find the best agreement (lowest difference)
        % % between AeroInt and NdInt
        % AeroInt_NdInt_match(min5loop) = find(AeroInt_NdInt_diff(:,min5loop) == ...
        %                                      nanmin(AeroInt_NdInt_diff(:,min5loop)), ...
        %                                      1, 'first');
        % 
        % % minimum difference between AeroInt and NdInt
        % AeroInt_NdInt_mindff = nanmin(AeroInt_NdInt_diff(:,min5loop));
        % 
        % % threshold for minimum difference
        % thresh_diff          = 0.1;
        % AeroInt_NdInt_thresh = FM_int_5min(AeroInt_NdInt_match(min5loop), min5loop) .* 0.1;
        % 
        % % get the critical droplet activation diameter
        % AeroInt_NdInt_Dc(min5loop) = Dc_5min(AeroInt_NdInt_match(min5loop),min5loop) .* (1e-6);

        % find dry diamter integration that is closest to
        % Nd (total): assuming minimum difference                        
        AeroInt_Nd_match = find(AeroInt_Nd_diff == ...
                                nanmin(AeroInt_Nd_diff), ...
                                1, 'first');

        % get the dry diameter that matches Nd from
        % integration
        AeroInt_Nd_Ddc = Dd(AeroInt_Nd_match) .* (1e6);

        if isempty(AeroInt_Nd_Ddc)
            seff_Wang25_flag_r = -100;

        else
        % select which supersaturation to retrieve 
        % if AeroInt_NdInt_mindff > AeroInt_NdInt_thresh
        %     if isnan(kappa_cloud_get_5min(min5loop))
        %         seff_Wang25_5min_r(min5loop)      = NaN;
        %         seff_Wang25_flag_5min_r(min5loop) = 1.100;
        %     else
                % minimum difference is too large; likely
                % suggests higher supersaturation than
                % retrievable from FM. Uses EQ 2 from Wang et
                % al. (2025), which kappa-kohler param.
                seff_Wang25_r = kappakohler(NaN, ...
                                            AeroInt_Nd_Ddc, ...
                                            Pier_kappa_cloud_get, ...
                                            1);
                seff_Wang25_flag_r = 0.000;
        end

        

                
               if seff_Wang25_r < 0
                   seff_Wang25_flag_r = seff_Wang25_flag_r + 0.001;
               elseif seff_Wang25_r > 1.2
                   seff_Wang25_flag_r = seff_Wang25_flag_r + 0.002;
               else
                   seff_Wang25_flag_r = seff_Wang25_flag_r + 0;
               end
        %     end
        % else 
            % solves for supersaturation using Wang et al.
            % (2019) parameterization (EQ 4) based on
            % kappa-kohler
            % seff_Wang25_5min_r(min5loop)      = (200 * A) / ...
            %                                     (3 * AeroInt_Nd_Dc(min5loop));
            % seff_Wang25_flag_5min_r(min5loop) = 1.000;
        % end

    % end


    % save data
    seff_Wang25_LowCloud_30min(get_cloud)      = seff_Wang25_r;
    seff_Wang25_flag_LowCloud_30min(get_cloud) = seff_Wang25_flag_r;
    


end % FOR: looping through cloud events



%% Supersaturation Retrieval - Low Cloud Events (5 min)
close all; clc

% empty vectors/matrices for filling
seff_DHM_kappa_LowCloud_5min      = NaN(1,length(EPCAPE_time_5min));
seff_DHM_kappa_flag_LowCloud_5min = NaN(1,length(EPCAPE_time_5min));
seff_Wang25_LowCloud_5min         = NaN(1,length(EPCAPE_time_5min));
seff_Wang25_flag_LowCloud_5min    = NaN(1,length(EPCAPE_time_5min));

% cloud indices
clouds_5min = find(LowCloud_class_5min==1);


for i = 1:length(clouds_5min)

    % get index of cloud
    get_cloud = clouds_5min(i);

    % get cloud data
    % Pier_kappa_cloud_get            = Pier_kappa_downscale_retime_5min(get_cloud);
    Nd_cloud_get                    = NDROP_Nd_retime_5min(get_cloud);
    Pier_DHM_cloud_get              = Pier_DHM_Bi_5min(get_cloud);
    Pier_NHM_cloud_get              = Pier_NHM_Bi_retime_5min(get_cloud);
    Pier_SMPS_NSD_cloud_get         = Pier_SMPS_NSD_retime_5min(:,get_cloud);
    FM120_DSD_cloud_get             = FM120_DSD_cloud_5min(:,get_cloud);
    
% 
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%% Hoppel Minimum Diameter & Kappa (Pier)  %%%%%%%%%%%%%%%%%%
% 
%    if isnan(Pier_DHM_cloud_get)
%        seff_DHM_kappa_r      = NaN;
%        seff_DHM_kappa_flag_r = 1.0;
%    elseif isnan(Pier_kappa_cloud_get)
%        seff_DHM_kappa_r      = NaN;
%        seff_DHM_kappa_flag_r = 1.0;
%    else
%        seff_DHM_kappa_r = kappakohler(NaN, ...
%                                       Pier_DHM_cloud_get, ...
%                                       Pier_kappa_cloud_get, ...
%                                       1);
%        seff_DHM_kappa_flag_r = 0.0;
%        if seff_DHM_kappa_r < 0
%            seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0.001;
%        elseif seff_DHM_kappa_r > 1.2
%            seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0.002;
%         else
%            seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0;
%         end
%    end
% 
%    % concatenate data
%    seff_DHM_kappa_LowCloud_5min(get_cloud)      = seff_DHM_kappa_r;
%    seff_DHM_kappa_flag_LowCloud_5min(get_cloud) = round(seff_DHM_kappa_flag_r,3);




% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%% Dry PNSD & FM120 (Wang et al., 2025) %%%%%%%%%%%%%%%%%%%%%
% 
%     % intialize flag to zero
%     seff_Wang25_flag_r = 0.0;
% 
%     % kappa-Kohler constants (Seinfeld & Pandis, 2016)
%     sig = 0.0728;       % surface tension of pure water (N/m^2)
%     Mw  = 18 * (1e-3);  % molecular weight of water (kg/mol)
%     R   = 8.314;        % universal gas constant (J/mol/K)
%     rho = 1e3;          % density of water (kg/m^3)
%     T   = 298.15;       % abs olute temperature (K)        
%     A   = ( (4 * sig * Mw) / (rho * R * T) ); % A term consolidation
% 
% 
%     % if all(isnan(Pier_SMPS_NSD_cloud_get),'all') || isnan(Pier_kappa_cloud_get) % || all(isnan(FM_DSD_TE_haze_get_5min),'all')
%     % 
%     %     seff_Wang25_r = NaN;
%     %     seff_Wang25_flag_r = 10.000;
%     % 
%     % else
%         % flip the dry PNSD diameter and convert to meters
%         Dd = flip(Pier_SMPS_d_mid) ./ (1e6);
% 
%         % create empty matrices for filling
%         SMPS_int = NaN(length(Pier_SMPS_d_mid), 1);
%         Dc       = NaN(length(Pier_SMPS_d_mid), 1);
% 
%         % loop through each SMPS diameter
%         for SMPSloop = 1:length(Pier_SMPS_d_mid)-1
% 
%             % integrate from largest diameter downwards
%             SMPS_int(SMPSloop,:) = nansum(Pier_SMPS_NSD_cloud_get(end-SMPSloop:end,:),1);
% 
%             % EQ. (10) Wang et al. (2025)
%             Dc(SMPSloop,:) = sqrt((3 .* Pier_kappa_cloud_get .* (Dd(SMPSloop).^(3))) ./ A) .* (1e6);
% 
%         end    
%         SMPS_int(SMPS_int==0) = -999; % remove where sum results in a zero value
% 
% 
%         % empty matrices to be filled (if conditions met)
%         Dc_FMidx                = NaN(size(Dc,1), 1);
%         FM_int                  = NaN(size(Dc,1), 1);
%         AeroInt_NdInt_diff      = NaN(size(Dc,1), 1);
%         AeroInt_Nd_diff         = NaN(size(Dc,1), 1);
%         AeroInt_NdInt_match     = NaN(size(Dc,1), 1);
%         % AeroInt_Nd_match        = NaN(1, size(Dc_5min,2));
%         % AeroInt_Nd_Dc           = NaN(1, size(Dc_5min,2));
%         % AeroInt_Nd_Ddc          = NaN(1, size(Dc_5min,2));
%         % seff_Wang25_5min_r      = NaN(1, size(Dc_5min,2));
%         % seff_Wang25_flag_5min_r = NaN(1, size(Dc_5min,2));
% 
% 
%         for Dcloop = 1:size(Dc,1) % loops through Dd/Dc diamters
% 
%             % calculate difference between integrated SMPS
%             % (AeroInt) and total Nd
%             AeroInt_Nd_diff(Dcloop) = abs(SMPS_int(Dcloop) - Nd_cloud_get);
% 
%             if all(isnan(FM120_DSD_cloud_get))
% 
%             else
%                 % find closest FM diameter match
%                 findDcidx = find(Dc(Dcloop) >= FM120_d_mid, 1, 'last')+1; 
% 
%                 if isempty(findDcidx) % doesn't find matching diameter
%                     FM_int(Dcloop) = NaN;
% 
%                 elseif findDcidx > length(FM120_d_mid) % identified index outside of FM diameter range
%                     FM_int(Dcloop) = NaN;
% 
%                 % elseif findDcidx < FM_d_cut % less than theoretical CVI cut
%                 %     FM_int(Dcloop, :) = NaN;
% 
%                 else
%                     Dc_FMidx(Dcloop) = findDcidx; % grab what the diameter index is 
% 
%                     % integrate (really sum because dN) DSD from Dc
%                     % to end of distribution
%                     FM_int(Dcloop) = nansum(FM120_DSD_cloud_get(Dc_FMidx(Dcloop):end));
% 
%                     % calculate difference between integrated SMPS
%                     % (AeroInt) and integrated Nd (NdInt)
%                     AeroInt_NdInt_diff(Dcloop) = abs(SMPS_int(Dcloop) - FM_int(Dcloop));
% 
%                 end % IF: diameter find index
% 
%             end % IF: check if there is a FM DSD
% 
%         end % FOR: looping through Dd/Dc diameters
% 
% 
%         % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%         % %%% Added this line because sometimes the whole
%         % %%% vector is zeros for AeroInt_NdInt_diff. %%%%%%%
%         % AeroInt_NdInt_diff(isnan(AeroInt_NdInt_diff(:,min5loop)),min5loop) = -999;
%         % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% 
%         % % find the best agreement (lowest difference)
%         % % between AeroInt and NdInt
%         % AeroInt_NdInt_match(min5loop) = find(AeroInt_NdInt_diff(:,min5loop) == ...
%         %                                      nanmin(AeroInt_NdInt_diff(:,min5loop)), ...
%         %                                      1, 'first');
%         % 
%         % % minimum difference between AeroInt and NdInt
%         % AeroInt_NdInt_mindff = nanmin(AeroInt_NdInt_diff(:,min5loop));
%         % 
%         % % threshold for minimum difference
%         % thresh_diff          = 0.1;
%         % AeroInt_NdInt_thresh = FM_int_5min(AeroInt_NdInt_match(min5loop), min5loop) .* 0.1;
%         % 
%         % % get the critical droplet activation diameter
%         % AeroInt_NdInt_Dc(min5loop) = Dc_5min(AeroInt_NdInt_match(min5loop),min5loop) .* (1e-6);
% 
%         % find dry diamter integration that is closest to
%         % Nd (total): assuming minimum difference                        
%         AeroInt_Nd_match = find(AeroInt_Nd_diff == ...
%                                 nanmin(AeroInt_Nd_diff), ...
%                                 1, 'first');
% 
%         % get the dry diameter that matches Nd from
%         % integration
%         AeroInt_Nd_Ddc = Dd(AeroInt_Nd_match) .* (1e6);
% 
%         % select which supersaturation to retrieve 
%         % if AeroInt_NdInt_mindff > AeroInt_NdInt_thresh
%         %     if isnan(kappa_cloud_get_5min(min5loop))
%         %         seff_Wang25_5min_r(min5loop)      = NaN;
%         %         seff_Wang25_flag_5min_r(min5loop) = 1.100;
%         %     else
%                 % minimum difference is too large; likely
%                 % suggests higher supersaturation than
%                 % retrievable from FM. Uses EQ 2 from Wang et
%                 % al. (2025), which kappa-kohler param.
%                 seff_Wang25_r = kappakohler(NaN, ...
%                                             AeroInt_Nd_Ddc, ...
%                                             Pier_kappa_cloud_get, ...
%                                             1);
%                 seff_Wang25_flag_r = 0.000;
% 
% 
%                if seff_Wang25_r < 0
%                    seff_Wang25_flag_r = seff_Wang25_flag_r + 0.001;
%                elseif seff_Wang25_r > 1.2
%                    seff_Wang25_flag_r = seff_Wang25_flag_r + 0.002;
%                else
%                    seff_Wang25_flag_r = seff_Wang25_flag_r + 0;
%                end
%         %     end
%         % else 
%             % solves for supersaturation using Wang et al.
%             % (2019) parameterization (EQ 4) based on
%             % kappa-kohler
%             % seff_Wang25_5min_r(min5loop)      = (200 * A) / ...
%             %                                     (3 * AeroInt_Nd_Dc(min5loop));
%             % seff_Wang25_flag_5min_r(min5loop) = 1.000;
%         % end
% 
%     % end
% 
% 
%     % save data
%     seff_Wang25_LowCloud_5min(get_cloud)      = seff_Wang25_r;
%     seff_Wang25_flag_LowCloud_5min(get_cloud) = seff_Wang25_flag_r;
% 


end % FOR: looping through cloud events




%% Supersaturation Retrieval - (Soledad Cloud Events)
close all; clc

% empty vectors/matrices for filling
seff_CCN_NDROP_SoledadCloud_1hr                   = [];
seff_CCN_NDROP_flag_SoledadCloud_1hr              = [];
NCCN_test_cloud_out_SoledadCloud_1hr              = [];
NCCN_spectra_cloud_out_SoledadCloud_1hr           = [];
NDROP_cloud_out_SoledadCloud_1hr                  = [];
CCN_supersat_pier_extrap_low_out_SoledadCloud_1hr = [];
CCN_supersat_pier_extrap_hi_out_SoledadCloud_1hr  = [];
NCCN_extrap_low_out_SoledadCloud_1hr              = [];
NCCN_extrap_hi_out_SoledadCloud_1hr               = [];
seff_NHM_CCN_SoledadCloud_1hr                     = [];
seff_NHM_CCN_flag_SoledadCloud_1hr                = [];
seff_DHM_kappa_SoledadCloud_30min                 = [];
seff_DHM_kappa_flag_SoledadCloud_30min            = [];
seff_Wang25_SoledadCloud_30min                    = [];
seff_Wang25_flag_SoledadCloud_30min               = [];
smax_ARG00_DL_SoledadCloud_30min                  = [];
smax_ARG00_AitAcc_DL_SoledadCloud_30min           = [];
smax_ARG00_DL_flag_SoledadCloud_30min             = [];
smax_ARG00_AitAcc_DL_flag_SoledadCloud_30min      = [];
smax_ARG00_KAZR_SoledadCloud_30min                = [];
smax_ARG00_AitAcc_KAZR_SoledadCloud_30min         = [];
smax_ARG00_KAZR_flag_SoledadCloud_30min           = [];
smax_ARG00_AitAcc_KAZR_flag_SoledadCloud_30min    = [];
seff_PSD_Nd_kappa_SoledadPreCloud_5min            = [];
seff_PSD_Nd_kappa_flag_SoledadPreCloud_5min       = [];
time_SoledadCloud_5min                            = [];
time_SoledadCloud_30min                           = [];
time_SoledadCloud_1hr                             = [];
Pier_kappa_precloud                               = NaN(1,length(cloud_starttime));
CCN_precloud                                      = NaN(6,length(cloud_starttime));
NDROP_precloud                                    = NaN(1,length(cloud_starttime));
Pier_ss_N_precloud                                = NaN(1,length(cloud_starttime));
Pier_ss_diam_precloud                             = NaN(1,length(cloud_starttime));
Pier_ss_gsd_precloud                              = NaN(1,length(cloud_starttime));
Pier_acc_N_precloud                               = NaN(1,length(cloud_starttime));
Pier_acc_diam_precloud                            = NaN(1,length(cloud_starttime));
Pier_acc_gsd_precloud                             = NaN(1,length(cloud_starttime));
Pier_ait_N_precloud                               = NaN(1,length(cloud_starttime));
Pier_ait_diam_precloud                            = NaN(1,length(cloud_starttime));
Pier_ait_gsd_precloud                             = NaN(1,length(cloud_starttime));
interpsonde_temp_precloud                         = NaN(length(interpsonde_height),length(cloud_starttime));
interpsonde_pres_precloud                         = NaN(length(interpsonde_height),length(cloud_starttime));
DL_pier_cbh_precloud                              = NaN(1,length(cloud_starttime));
DL_pier_cbw25_precloud                            = NaN(1,length(cloud_starttime));
DL_pier_cbw50_precloud                            = NaN(1,length(cloud_starttime));
DL_pier_cbw75_precloud                            = NaN(1,length(cloud_starttime));
KAZR_Vd_precloud                                  = NaN(length(ARSCL_KAZR_z),length(cloud_starttime));
Pier_DHM_precloud                                 = NaN(1,length(cloud_starttime));
Pier_NHM_precloud                                 = NaN(1,length(cloud_starttime));
Pier_SMPS_NSD_precloud                            = NaN(length(Pier_SMPS_d_mid),length(cloud_starttime));
FM120_DSD_precloud                                = NaN(length(FM120_d_mid),length(cloud_starttime));
Pier_kappa_cloud                                  = NaN(1,length(cloud_starttime));
CCN_cloud                                         = NaN(6,length(cloud_starttime));
NDROP_cloud                                       = NaN(1,length(cloud_starttime));
Pier_ss_N_cloud                                   = NaN(1,length(cloud_starttime));
Pier_ss_diam_cloud                                = NaN(1,length(cloud_starttime));
Pier_ss_gsd_cloud                                 = NaN(1,length(cloud_starttime));
Pier_acc_N_cloud                                  = NaN(1,length(cloud_starttime));
Pier_acc_diam_cloud                               = NaN(1,length(cloud_starttime));
Pier_acc_gsd_cloud                                = NaN(1,length(cloud_starttime));
Pier_ait_N_cloud                                  = NaN(1,length(cloud_starttime));
Pier_ait_diam_cloud                               = NaN(1,length(cloud_starttime));
Pier_ait_gsd_cloud                                = NaN(1,length(cloud_starttime));
interpsonde_temp_cloud                            = NaN(length(interpsonde_height),length(cloud_starttime));
interpsonde_pres_cloud                            = NaN(length(interpsonde_height),length(cloud_starttime));
DL_pier_cbh_cloud                                 = NaN(1,length(cloud_starttime));
DL_pier_cbw25_cloud                               = NaN(1,length(cloud_starttime));
DL_pier_cbw50_cloud                               = NaN(1,length(cloud_starttime));
DL_pier_cbw75_cloud                               = NaN(1,length(cloud_starttime));
KAZR_Vd_cloud                                     = NaN(length(ARSCL_KAZR_z),length(cloud_starttime));
Pier_DHM_cloud                                    = NaN(1,length(cloud_starttime));
Pier_NHM_cloud                                    = NaN(1,length(cloud_starttime));
Pier_SMPS_NSD_cloud                               = NaN(length(Pier_SMPS_d_mid),length(cloud_starttime));
FM120_DSD_cloud                                   = NaN(length(FM120_d_mid),length(cloud_starttime));
NDROP_LWP_cloud                                   = NaN(1,length(cloud_starttime));
NDROP_tauc_cloud                                  = NaN(1,length(cloud_starttime));
NDROP_CTH_cloud                                   = NaN(1,length(cloud_starttime));
NDROP_CBH_cloud                                   = NaN(1,length(cloud_starttime));
NDROP_cloud_dz_cloud                              = NaN(1,length(cloud_starttime));
DL_pier_sigma_w_cloud                             = NaN(1,length(cloud_starttime));
DL_pier_wstar_cloud                               = NaN(1,length(cloud_starttime));
Pier_kappa_postcloud                              = NaN(1,length(cloud_starttime));
CCN_postcloud                                     = NaN(6,length(cloud_starttime));
NDROP_postcloud                                   = NaN(1,length(cloud_starttime));
Pier_ss_N_postcloud                               = NaN(1,length(cloud_starttime));
Pier_ss_diam_postcloud                            = NaN(1,length(cloud_starttime));
Pier_ss_gsd_postcloud                             = NaN(1,length(cloud_starttime));
Pier_acc_N_postcloud                              = NaN(1,length(cloud_starttime));
Pier_acc_diam_postcloud                           = NaN(1,length(cloud_starttime));
Pier_acc_gsd_postcloud                            = NaN(1,length(cloud_starttime));
Pier_ait_N_postcloud                              = NaN(1,length(cloud_starttime));
Pier_ait_diam_postcloud                           = NaN(1,length(cloud_starttime));
Pier_ait_gsd_postcloud                            = NaN(1,length(cloud_starttime));
interpsonde_temp_postcloud                        = NaN(length(interpsonde_height),length(cloud_starttime));
interpsonde_pres_postcloud                        = NaN(length(interpsonde_height),length(cloud_starttime));
DL_pier_cbh_postcloud                             = NaN(1,length(cloud_starttime));
DL_pier_cbw25_postcloud                           = NaN(1,length(cloud_starttime));
DL_pier_cbw50_postcloud                           = NaN(1,length(cloud_starttime));
DL_pier_cbw75_postcloud                           = NaN(1,length(cloud_starttime));
KAZR_Vd_postcloud                                 = NaN(length(ARSCL_KAZR_z),length(cloud_starttime));
Pier_DHM_postcloud                                = NaN(1,length(cloud_starttime));
Pier_NHM_postcloud                                = NaN(1,length(cloud_starttime));
Pier_SMPS_NSD_postcloud                           = NaN(length(Pier_SMPS_d_mid),length(cloud_starttime));
FM120_DSD_postcloud                               = NaN(length(FM120_d_mid),length(cloud_starttime));
seff_CCN_NDROP_SoledadPreCloud_5min               = [];
seff_CCN_NDROP_flag_SoledadPreCloud_5min          = [];
NCCN_test_cloud_out_SoledadPreCloud_5min          = [];
NCCN_spectra_cloud_out_SoledadPreCloud_5min       = [];
NDROP_cloud_out_SoledadPreCloud_5min              = [];
NCCN_extrap_low_out_SoledadPreCloud_5min          = [];
NCCN_extrap_hi_out_SoledadPreCloud_5min           = [];
cloudID_5min                                      = [];
cloudID_30min                                     = [];
cloudID_1hr                                       = [];

smax_ARG00_sigma_w_SoledadCloud_30min               = [];
smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min        = [];
smax_ARG00_sigma_w_flag_SoledadCloud_30min          = [];
smax_ARG00_AitAcc_sigma_w_flag_SoledadCloud_30min   = [];

smax_ARG00_wstar_SoledadCloud_30min               = [];
smax_ARG00_AitAcc_wstar_SoledadCloud_30min        = [];
smax_ARG00_wstar_flag_SoledadCloud_30min          = [];
smax_ARG00_AitAcc_wstar_flag_SoledadCloud_30min   = [];

Nd_ARG00_DL_SoledadCloud_30min              = [];
Nd_ARG00_AitAcc_DL_SoledadCloud_30min       = [];
Nd_ARG00_sigma_w_SoledadCloud_30min         = [];
Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min  = [];
Nd_ARG00_wstar_SoledadCloud_30min           = [];
Nd_ARG00_AitAcc_wstar_SoledadCloud_30min    = [];

Dact_ARG00_DL_SoledadCloud_30min               = [];
Dact_ARG00_AitAcc_DL_SoledadCloud_30min        = [];
Dact_ARG00_sigma_w_SoledadCloud_30min          = [];
Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min   = [];
Dact_ARG00_wstar_SoledadCloud_30min            = [];
Dact_ARG00_AitAcc_wstar_SoledadCloud_30min     = [];

seff_CCN_FM120_SoledadCloud_1hr      = [];
seff_CCN_FM120_flag_SoledadCloud_1hr = [];
           


for i = 1:length(cloud_starttime)

    if isnan(cloud_starttime(i))

    elseif i == 17
        % SKIPPING INDEX 17 FOR NOW BECAUSE INTERPOLATION ISSUE

    elseif i == 90
        % SKIPPING INDEX 90 FOR NOW BECAUSE SOMETHING WEIRD HAPPEND WITH
        % TIME

    else

        % get index of cloud (5-min)
        get_cloud_5min  = find(EPCAPE_time_datenum_5min >= cloud_starttime(i) & ...
                               EPCAPE_time_datenum_5min < cloud_endtime(i));
        get_cloud_30min = find(EPCAPE_time_datenum_30min >= cloud_starttime(i) & ...
                               EPCAPE_time_datenum_30min < cloud_endtime(i));
        get_cloud_1hr   = find(EPCAPE_time_datenum_1hr >= cloud_starttime(i) & ...
                               EPCAPE_time_datenum_1hr < cloud_endtime(i));
        get_cloud_2hr   = find(EPCAPE_time_datenum_2hr >= cloud_starttime(i) & ...
                               EPCAPE_time_datenum_2hr < cloud_endtime(i));



        % get index of precloud
        get_precloud_5min  = find(EPCAPE_time_datenum_5min >= PreCloud_starttime(i) & ...
                                 EPCAPE_time_datenum_5min < PreCloud_endtime(i));
        get_precloud_30min = find(EPCAPE_time_datenum_30min >= PreCloud_starttime(i) & ...
                                 EPCAPE_time_datenum_30min < PreCloud_endtime(i));
        get_precloud_1hr   = find(EPCAPE_time_datenum_1hr >= PreCloud_starttime(i) & ...
                                 EPCAPE_time_datenum_1hr < PreCloud_endtime(i));
        get_precloud_2hr   = find(EPCAPE_time_datenum_2hr >= PreCloud_starttime(i) & ...
                                 EPCAPE_time_datenum_2hr < PreCloud_endtime(i));


        % get index of postcloud
        get_postcloud_5min  = find(EPCAPE_time_datenum_5min >= PostCloud_starttime(i) & ...
                                   EPCAPE_time_datenum_5min < PostCloud_endtime(i));
        get_postcloud_30min = find(EPCAPE_time_datenum_30min >= PostCloud_starttime(i) & ...
                                   EPCAPE_time_datenum_30min < PostCloud_endtime(i));
        get_postcloud_1hr   = find(EPCAPE_time_datenum_1hr >= PostCloud_starttime(i) & ...
                                   EPCAPE_time_datenum_1hr < PostCloud_endtime(i));
        get_postcloud_2hr   = find(EPCAPE_time_datenum_2hr >= PostCloud_starttime(i) & ...
                                   EPCAPE_time_datenum_2hr < PostCloud_endtime(i));


        % get cloud data 
        time_cloud_get_5min                  = EPCAPE_time_datenum_5min(get_cloud_5min)';
        time_cloud_get_30min                 = EPCAPE_time_datenum_30min(get_cloud_30min)';
        time_cloud_get_1hr                   = EPCAPE_time_datenum_1hr(get_cloud_1hr)';
        time_cloud_get_2hr                   = EPCAPE_time_datenum_2hr(get_cloud_2hr)';
        Pier_kappa_cloud_get_30min           = Pier_kappa_cloud_30min(get_cloud_30min);
        CCN_cloud_get_1hr                    = Pier_NCCN_cloud_1hr(:,get_cloud_1hr);
        NDROP_cloud_get_5min                 = NDROP_Nd_cloud_5min(get_cloud_5min);
        Pier_ss_N_cloud_get_5min             = Pier_ss_N_Bi_cloud_5min(get_cloud_5min);
        Pier_ss_diam_cloud_get_5min          = Pier_ss_diam_Bi_cloud_5min(get_cloud_5min);
        Pier_ss_gsd_cloud_get_5min           = Pier_ss_gsd_Bi_cloud_5min(get_cloud_5min);
        Pier_acc_N_cloud_get_5min            = Pier_acc_N_Bi_cloud_5min(get_cloud_5min);
        Pier_acc_diam_cloud_get_5min         = Pier_acc_diam_Bi_cloud_5min(get_cloud_5min);
        Pier_acc_gsd_cloud_get_5min          = Pier_acc_gsd_Bi_cloud_5min(get_cloud_5min);
        Pier_ait_N_cloud_get_5min            = Pier_ait_N_Bi_cloud_5min(get_cloud_5min);
        Pier_ait_diam_cloud_get_5min         = Pier_ait_diam_Bi_cloud_5min(get_cloud_5min);
        Pier_ait_gsd_cloud_get_5min          = Pier_ait_gsd_Bi_cloud_5min(get_cloud_5min);   
        interpsonde_temp_cloud_get_5min      = interpsonde_temp_cloud_5min(:,get_cloud_5min);
        interpsonde_pres_cloud_get_5min      = interpsonde_pres_cloud_5min(:,get_cloud_5min);
        DL_pier_cbh_cloud_get_30min          = DL_pier_cbh_cloud_30min(get_cloud_30min);
        DL_pier_cbw25_cloud_get_30min        = DL_pier_cbw25_cloud_30min(get_cloud_30min);
        DL_pier_cbw50_cloud_get_30min        = DL_pier_cbw50_cloud_30min(get_cloud_30min);
        DL_pier_cbw75_cloud_get_30min        = DL_pier_cbw75_cloud_30min(get_cloud_30min);
        DL_pier_w50_cloud_get_30min          = DL_pier_w50_cloud_30min(:,get_cloud_30min);
        KAZR_Vd_cloud_get_30min              = KAZR_Vd_cloud_30min(:,get_cloud_30min);
        Pier_DHM_cloud_get_5min              = Pier_DHM_Bi_cloud_5min(get_cloud_5min);
        Pier_NHM_cloud_get_5min              = Pier_NHM_Bi_cloud_5min(get_cloud_5min);
        Pier_SMPS_NSD_cloud_get_5min         = Pier_SMPS_NSD_cloud_5min(:,get_cloud_5min);
        FM120_DSD_cloud_get_5min             = FM120_DSD_cloud_5min(:,get_cloud_5min);
        NDROP_LWP_cloud_get_5min             = NDROP_LWP_cloud_5min(get_cloud_5min);
        NDROP_tauc_cloud_get_5min            = NDROP_tauc_cloud_5min(get_cloud_5min);
        NDROP_CTH_cloud_get_5min             = NDROP_CTH_cloud_5min(get_cloud_5min);
        NDROP_CBH_cloud_get_5min             = NDROP_CBH_cloud_5min(get_cloud_5min);
        NDROP_cloud_dz_cloud_get_5min        = NDROP_cloud_dz_cloud_5min(get_cloud_5min);
        DL_pier_sigma_w_cloud_get_30min      = DL_pier_sigma_w_SoledadCloud_cloud_30min(get_cloud_30min);
        DL_pier_wstar_cloud_get_30min        = DL_pier_wstar_SoledadCloud_cloud_30min(get_cloud_30min);
        FM120_Nd_cut_cloud_get_5min          = sum(FM120_DSD_cloud_5min(FM_d_cut:end,get_cloud_5min,:));
        FM120_Nd_cloud_get_5min              = sum(FM120_DSD_cloud_5min(:,get_cloud_5min,:));



        % get precloud data 
        time_precloud_get_5min                  = EPCAPE_time_datenum_5min(get_precloud_5min)';
        time_precloud_get_30min                 = EPCAPE_time_datenum_30min(get_precloud_30min)';
        time_precloud_get_1hr                   = EPCAPE_time_datenum_1hr(get_precloud_1hr)';
        time_precloud_get_2hr                   = EPCAPE_time_datenum_2hr(get_precloud_2hr)';
        Pier_kappa_precloud_get_30min           = Pier_kappa_30min(get_precloud_30min);
        CCN_precloud_get_1hr                    = Pier_CCN_corrected_retime_1hr(:,get_precloud_1hr);
        Pier_ss_N_precloud_get_5min             = Pier_ss_N_Bi_5min(get_precloud_5min);
        Pier_ss_diam_precloud_get_5min          = Pier_ss_diam_Bi_5min(get_precloud_5min);
        Pier_ss_gsd_precloud_get_5min           = Pier_ss_gsd_Bi_5min(get_precloud_5min);
        Pier_acc_N_precloud_get_5min            = Pier_acc_N_Bi_5min(get_precloud_5min);
        Pier_acc_diam_precloud_get_5min         = Pier_acc_diam_Bi_5min(get_precloud_5min);
        Pier_acc_gsd_precloud_get_5min          = Pier_acc_gsd_Bi_5min(get_precloud_5min);
        Pier_ait_N_precloud_get_5min            = Pier_ait_N_Bi_5min(get_precloud_5min);
        Pier_ait_diam_precloud_get_5min         = Pier_ait_diam_Bi_5min(get_precloud_5min);
        Pier_ait_gsd_precloud_get_5min          = Pier_ait_gsd_Bi_5min(get_precloud_5min);   
        interpsonde_temp_precloud_get_5min      = interpsonde_temp_retime_5min(:,get_precloud_5min);
        interpsonde_pres_precloud_get_5min      = interpsonde_pres_retime_5min(:,get_precloud_5min);
        DL_pier_cbh_precloud_get_30min          = DL_pier_cbh_retime_30min(get_precloud_30min);
        DL_pier_cbw25_precloud_get_30min        = DL_pier_cbw25_retime_30min(get_precloud_30min);
        DL_pier_cbw50_precloud_get_30min        = DL_pier_cbw50_retime_30min(get_precloud_30min);
        DL_pier_cbw75_precloud_get_30min        = DL_pier_cbw75_retime_30min(get_precloud_30min);
        KAZR_Vd_precloud_get_30min              = KAZR_Vd_retime_30min(:,get_precloud_30min);
        Pier_DHM_precloud_get_5min              = Pier_DHM_Bi_5min(get_precloud_5min);
        Pier_NHM_precloud_get_5min              = Pier_NHM_Bi_retime_5min(get_precloud_5min);
        Pier_SMPS_NSD_precloud_get_5min         = Pier_SMPS_NSD_retime_5min(:,get_precloud_5min);
        FM120_DSD_precloud_get_5min             = FM120_DSD_retime_5min(:,get_precloud_5min);
        

        % get postcloud data 
        time_postcloud_get_5min                  = EPCAPE_time_datenum_5min(get_postcloud_5min)';
        time_postcloud_get_30min                 = EPCAPE_time_datenum_30min(get_postcloud_30min)';
        time_postcloud_get_1hr                   = EPCAPE_time_datenum_1hr(get_postcloud_1hr)';
        time_postcloud_get_2hr                   = EPCAPE_time_datenum_2hr(get_postcloud_2hr)';
        Pier_kappa_postcloud_get_30min           = Pier_kappa_30min(get_postcloud_30min);
        CCN_postcloud_get_1hr                    = Pier_CCN_corrected_retime_1hr(:,get_postcloud_1hr);
        Pier_ss_N_postcloud_get_5min             = Pier_ss_N_Bi_5min(get_postcloud_5min);
        Pier_ss_diam_postcloud_get_5min          = Pier_ss_diam_Bi_5min(get_postcloud_5min);
        Pier_ss_gsd_postcloud_get_5min           = Pier_ss_gsd_Bi_5min(get_postcloud_5min);
        Pier_acc_N_postcloud_get_5min            = Pier_acc_N_Bi_5min(get_postcloud_5min);
        Pier_acc_diam_postcloud_get_5min         = Pier_acc_diam_Bi_5min(get_postcloud_5min);
        Pier_acc_gsd_postcloud_get_5min          = Pier_acc_gsd_Bi_5min(get_postcloud_5min);
        Pier_ait_N_postcloud_get_5min            = Pier_ait_N_Bi_5min(get_postcloud_5min);
        Pier_ait_diam_postcloud_get_5min         = Pier_ait_diam_Bi_5min(get_postcloud_5min);
        Pier_ait_gsd_postcloud_get_5min          = Pier_ait_gsd_Bi_5min(get_postcloud_5min);   
        interpsonde_temp_postcloud_get_5min      = interpsonde_temp_retime_5min(:,get_postcloud_5min);
        interpsonde_pres_postcloud_get_5min      = interpsonde_pres_retime_5min(:,get_postcloud_5min);
        DL_pier_cbh_postcloud_get_30min          = DL_pier_cbh_retime_30min(get_postcloud_30min);
        DL_pier_cbw25_postcloud_get_30min        = DL_pier_cbw25_retime_30min(get_postcloud_30min);
        DL_pier_cbw50_postcloud_get_30min        = DL_pier_cbw50_retime_30min(get_postcloud_30min);
        DL_pier_cbw75_postcloud_get_30min        = DL_pier_cbw75_retime_30min(get_postcloud_30min);
        KAZR_Vd_postcloud_get_30min              = KAZR_Vd_retime_30min(:,get_postcloud_30min);
        Pier_DHM_postcloud_get_5min              = Pier_DHM_Bi_5min(get_postcloud_5min);
        Pier_NHM_postcloud_get_5min              = Pier_NHM_Bi_retime_5min(get_postcloud_5min);
        Pier_SMPS_NSD_postcloud_get_5min         = Pier_SMPS_NSD_retime_5min(:,get_postcloud_5min);
        FM120_DSD_postcloud_get_5min             = FM120_DSD_retime_5min(:,get_postcloud_5min);
      


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%% Compute Event Averages %%%%%%%%%%%%%%%%%%%%%%%%%%
        
        Pier_kappa_precloud(i)            = nanmean(Pier_kappa_precloud_get_30min);
        CCN_precloud(:,i)                 = nanmean(CCN_precloud_get_1hr,2);
        Pier_ss_N_precloud(i)             = nanmean(Pier_ss_N_precloud_get_5min);
        Pier_ss_diam_precloud(i)          = nanmean(Pier_ss_diam_precloud_get_5min);
        Pier_ss_gsd_precloud(i)           = nanmean(Pier_ss_gsd_precloud_get_5min);
        Pier_acc_N_precloud(i)            = nanmean(Pier_acc_N_precloud_get_5min);
        Pier_acc_diam_precloud(i)         = nanmean(Pier_acc_diam_precloud_get_5min);
        Pier_acc_gsd_precloud(i)          = nanmean(Pier_acc_gsd_precloud_get_5min);
        Pier_ait_N_precloud(i)            = nanmean(Pier_ait_N_precloud_get_5min);
        Pier_ait_diam_precloud(i)         = nanmean(Pier_ait_diam_precloud_get_5min);
        Pier_ait_gsd_precloud(i)          = nanmean(Pier_ait_gsd_precloud_get_5min);
        interpsonde_temp_precloud(:,i)    = nanmean(interpsonde_temp_precloud_get_5min,2);
        interpsonde_pres_precloud(:,i)    = nanmean(interpsonde_pres_precloud_get_5min,2);
        DL_pier_cbh_precloud(i)           = nanmean(DL_pier_cbh_precloud_get_30min);
        DL_pier_cbw25_precloud(i)         = nanmean(DL_pier_cbw25_precloud_get_30min);
        DL_pier_cbw50_precloud(i)         = nanmean(DL_pier_cbw50_precloud_get_30min);
        DL_pier_cbw75_precloud(i)         = nanmean(DL_pier_cbw75_precloud_get_30min);
        KAZR_Vd_precloud(:,i)             = nanmean(KAZR_Vd_precloud_get_30min,2);
        Pier_DHM_precloud(i)              = nanmean(Pier_DHM_precloud_get_5min);
        Pier_NHM_precloud(i)              = nanmean(Pier_NHM_precloud_get_5min);
        Pier_SMPS_NSD_precloud(:,i)       = nanmean(Pier_SMPS_NSD_precloud_get_5min,2);
       
        Pier_kappa_cloud(i)            = nanmean(Pier_kappa_cloud_get_30min);
        CCN_cloud(:,i)                 = nanmean(CCN_cloud_get_1hr,2);
        NDROP_cloud(i)                 = nanmean(NDROP_cloud_get_5min);
        Pier_ss_N_cloud(i)             = nanmean(Pier_ss_N_cloud_get_5min);
        Pier_ss_diam_cloud(i)          = nanmean(Pier_ss_diam_cloud_get_5min);
        Pier_ss_gsd_cloud(i)           = nanmean(Pier_ss_gsd_cloud_get_5min);
        Pier_acc_N_cloud(i)            = nanmean(Pier_acc_N_cloud_get_5min);
        Pier_acc_diam_cloud(i)         = nanmean(Pier_acc_diam_cloud_get_5min);
        Pier_acc_gsd_cloud(i)          = nanmean(Pier_acc_gsd_cloud_get_5min);
        Pier_ait_N_cloud(i)            = nanmean(Pier_ait_N_cloud_get_5min);
        Pier_ait_diam_cloud(i)         = nanmean(Pier_ait_diam_cloud_get_5min);
        Pier_ait_gsd_cloud(i)          = nanmean(Pier_ait_gsd_cloud_get_5min);
        interpsonde_temp_cloud(:,i)    = nanmean(interpsonde_temp_cloud_get_5min,2);
        interpsonde_pres_cloud(:,i)    = nanmean(interpsonde_pres_cloud_get_5min,2);
        DL_pier_cbh_cloud(i)           = nanmean(DL_pier_cbh_cloud_get_30min);
        DL_pier_cbw25_cloud(i)         = nanmean(DL_pier_cbw25_cloud_get_30min);
        DL_pier_cbw50_cloud(i)         = nanmean(DL_pier_cbw50_cloud_get_30min);
        DL_pier_cbw75_cloud(i)         = nanmean(DL_pier_cbw75_cloud_get_30min);
        KAZR_Vd_cloud(:,i)             = nanmean(KAZR_Vd_cloud_get_30min,2);
        Pier_DHM_cloud(i)              = nanmean(Pier_DHM_cloud_get_5min);
        Pier_NHM_cloud(i)              = nanmean(Pier_NHM_cloud_get_5min);
        Pier_SMPS_NSD_cloud(:,i)       = nanmean(Pier_SMPS_NSD_cloud_get_5min,2);
        FM120_DSD_cloud(:,i)           = nanmean(FM120_DSD_cloud_get_5min,2);
        NDROP_LWP_cloud(:,i)           = nanmean(NDROP_LWP_cloud_get_5min);
        NDROP_tauc_cloud(:,i)          = nanmean(NDROP_tauc_cloud_get_5min);
        NDROP_CTH_cloud(:,i)           = nanmean(NDROP_CTH_cloud_get_5min);
        NDROP_CBH_cloud(:,i)           = nanmean(NDROP_CBH_cloud_get_5min);
        NDROP_cloud_dz_cloud(:,i)      = nanmean(NDROP_cloud_dz_cloud_get_5min);
        DL_pier_sigma_w_cloud(:,i)     = nanmean(DL_pier_sigma_w_cloud_get_30min);
        DL_pier_wstar_cloud(:,i)       = nanmean(DL_pier_wstar_cloud_get_30min);

        Pier_kappa_postcloud(i)            = nanmean(Pier_kappa_postcloud_get_30min);
        CCN_postcloud(:,i)                 = nanmean(CCN_postcloud_get_1hr,2);
        Pier_ss_N_postcloud(i)             = nanmean(Pier_ss_N_postcloud_get_5min);
        Pier_ss_diam_postcloud(i)          = nanmean(Pier_ss_diam_postcloud_get_5min);
        Pier_ss_gsd_postcloud(i)           = nanmean(Pier_ss_gsd_postcloud_get_5min);
        Pier_acc_N_postcloud(i)            = nanmean(Pier_acc_N_postcloud_get_5min);
        Pier_acc_diam_postcloud(i)         = nanmean(Pier_acc_diam_postcloud_get_5min);
        Pier_acc_gsd_postcloud(i)          = nanmean(Pier_acc_gsd_postcloud_get_5min);
        Pier_ait_N_postcloud(i)            = nanmean(Pier_ait_N_postcloud_get_5min);
        Pier_ait_diam_postcloud(i)         = nanmean(Pier_ait_diam_postcloud_get_5min);
        Pier_ait_gsd_postcloud(i)          = nanmean(Pier_ait_gsd_postcloud_get_5min);
        interpsonde_temp_postcloud(:,i)    = nanmean(interpsonde_temp_postcloud_get_5min,2);
        interpsonde_pres_postcloud(:,i)    = nanmean(interpsonde_pres_postcloud_get_5min,2);
        DL_pier_cbh_postcloud(i)           = nanmean(DL_pier_cbh_postcloud_get_30min);
        DL_pier_cbw25_postcloud(i)         = nanmean(DL_pier_cbw25_postcloud_get_30min);
        DL_pier_cbw50_postcloud(i)         = nanmean(DL_pier_cbw50_postcloud_get_30min);
        DL_pier_cbw75_postcloud(i)         = nanmean(DL_pier_cbw75_postcloud_get_30min);
        KAZR_Vd_postcloud(:,i)             = nanmean(KAZR_Vd_postcloud_get_30min,2);
        Pier_DHM_postcloud(i)              = nanmean(Pier_DHM_postcloud_get_5min);
        Pier_NHM_postcloud(i)              = nanmean(Pier_NHM_postcloud_get_5min);
        Pier_SMPS_NSD_postcloud(:,i)       = nanmean(Pier_SMPS_NSD_postcloud_get_5min,2);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%% Compute Time Averages %%%%%%%%%%%%%%%%%%%%%%%%%%%

        cloud_timetable = timetable(datetime(time_cloud_get_5min', 'ConvertFrom', 'datenum'), ...
                                    NDROP_cloud_get_5min',... % 1
                                    Pier_ss_N_cloud_get_5min',... % 2
                                    Pier_ss_diam_cloud_get_5min',... % 3
                                    Pier_ss_gsd_cloud_get_5min',... % 4
                                    Pier_acc_N_cloud_get_5min',... % 5
                                    Pier_acc_diam_cloud_get_5min',... % 6
                                    Pier_acc_gsd_cloud_get_5min',... % 7 
                                    Pier_ait_N_cloud_get_5min',... % 8
                                    Pier_ait_diam_cloud_get_5min',... % 9
                                    Pier_ait_gsd_cloud_get_5min',... % 10
                                    interpsonde_temp_cloud_get_5min',... % 11
                                    interpsonde_pres_cloud_get_5min',... % 12
                                    Pier_DHM_cloud_get_5min',... % 13
                                    Pier_NHM_cloud_get_5min',... % 14
                                    Pier_SMPS_NSD_cloud_get_5min', ... % 15
                                    FM120_DSD_cloud_get_5min',... % 16
                                    FM120_Nd_cut_cloud_get_5min',... % 17
                                    FM120_Nd_cloud_get_5min'); % 18

        cloud_retime_30min = retime(cloud_timetable, datetime(time_cloud_get_30min, 'ConvertFrom', 'datenum'), 'mean');
        time_cloud_get_30min                  = datenum(cloud_retime_30min.Time)';
        NDROP_cloud_get_30min                 = cloud_retime_30min.Var1';
        Pier_ss_N_cloud_get_30min             = cloud_retime_30min.Var2';
        Pier_ss_diam_cloud_get_30min          = cloud_retime_30min.Var3';
        Pier_ss_gsd_cloud_get_30min           = cloud_retime_30min.Var4';
        Pier_acc_N_cloud_get_30min            = cloud_retime_30min.Var5';
        Pier_acc_diam_cloud_get_30min         = cloud_retime_30min.Var6';
        Pier_acc_gsd_cloud_get_30min          = cloud_retime_30min.Var7';
        Pier_ait_N_cloud_get_30min            = cloud_retime_30min.Var8';
        Pier_ait_diam_cloud_get_30min         = cloud_retime_30min.Var9';
        Pier_ait_gsd_cloud_get_30min          = cloud_retime_30min.Var10';
        interpsonde_temp_cloud_get_30min      = cloud_retime_30min.Var11';
        interpsonde_pres_cloud_get_30min      = cloud_retime_30min.Var12';
        Pier_DHM_cloud_get_30min              = cloud_retime_30min.Var13';
        Pier_NHM_cloud_get_30min              = cloud_retime_30min.Var14';
        Pier_SMPS_NSD_cloud_get_30min         = cloud_retime_30min.Var15';
        FM120_DSD_cloud_get_30min             = cloud_retime_30min.Var16'; 
        


        cloud_retime_1hr = retime(cloud_timetable, datetime(time_cloud_get_1hr, 'ConvertFrom', 'datenum'), 'mean');
        time_cloud_get_1hr       = datenum(cloud_retime_1hr.Time)';
        NDROP_cloud_get_1hr      = cloud_retime_1hr.Var1';   
        Pier_NHM_cloud_get_1hr   = cloud_retime_1hr.Var14';
        FM120_Nd_cut_cloud_get_1hr = cloud_retime_1hr.Var17';
        FM120_Nd_cloud_get_1hr     = cloud_retime_1hr.Var18';
        

        % put 30 min data on same time as re-averaged
        cloud_get_retime_30min = retime(timetable(EPCAPE_time_30min(get_cloud_30min)', ...
                                                  Pier_kappa_cloud_get_30min',...
                                                  DL_pier_cbh_cloud_get_30min',...
                                                  DL_pier_cbw25_cloud_get_30min',...
                                                  DL_pier_cbw50_cloud_get_30min',...
                                                  DL_pier_cbw75_cloud_get_30min',...
                                                  KAZR_Vd_cloud_get_30min'), ...
                                         datetime(time_cloud_get_30min', 'ConvertFrom', 'datenum'), 'mean');
        Pier_kappa_cloud_get_30min = cloud_get_retime_30min.Var1';
        DL_pier_cbh_cloud_get_30min   = cloud_get_retime_30min.Var2';
        DL_pier_cbw25_cloud_get_30min = cloud_get_retime_30min.Var3';
        DL_pier_cbw50_cloud_get_30min = cloud_get_retime_30min.Var4';
        DL_pier_cbw75_cloud_get_30min = cloud_get_retime_30min.Var5';
        KAZR_Vd_cloud_get_30min       = cloud_get_retime_30min.Var6';


        % put 1hr data on same time as re-averaged
        cloud_get_retime_1hr = retime(timetable(EPCAPE_time_1hr(get_cloud_1hr)', ...
                                                CCN_cloud_get_1hr',...
                                                FM120_Nd_cut_cloud_get_1hr',...
                                                FM120_Nd_cloud_get_1hr'), ...
                                         datetime(time_cloud_get_1hr', 'ConvertFrom', 'datenum'), 'mean');
        CCN_cloud_get_1hr = cloud_get_retime_1hr.Var1';
        FM120_Nd_cut_cloud_get_1hr = cloud_get_retime_1hr.Var2';
        FM120_Nd_cloud_get_1hr     = cloud_get_retime_1hr.Var3';



        % save time
        time_SoledadCloud_5min  = [time_SoledadCloud_5min time_cloud_get_5min];
        time_SoledadCloud_30min = [time_SoledadCloud_30min time_cloud_get_30min];
        time_SoledadCloud_1hr   = [time_SoledadCloud_1hr time_cloud_get_1hr];

        % get cloud ID for each time average
        cloudID_5min_r  = repmat(i, 1, length(time_cloud_get_5min));
        cloudID_5min    = [cloudID_5min cloudID_5min_r];
        cloudID_30min_r = repmat(i, 1, length(time_cloud_get_30min));
        cloudID_30min   = [cloudID_30min cloudID_30min_r];
        cloudID_1hr_r   = repmat(i, 1, length(time_cloud_get_1hr));
        cloudID_1hr     = [cloudID_1hr cloudID_1hr_r];


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%% Retrievals for Hourly Data (CCN) %%%%%%%%%%%%%%%%%%%%    
        for hr_idx = 1:length(time_cloud_get_1hr)

            % set flags to zero initially
            seff_CCN_NDROP_flag_r = 0.00;
            seff_CCN_FM120_flag_r = 0.00;
            seff_NHM_CCN_flag_r   = 0.00;

            % Check how much data available in each spectra
            NCCN_check = sum(isnan(CCN_cloud_get_1hr(:,hr_idx)));
        
            %%%%%%%% CHECKING NCCN DATA, interpolating if needed %%%%%%%%%%
            if NCCN_check > 4 % 80+% data is missing, cannot be used for retrieval
                NCCN_test_cloud = NaN(length(CCN_supersat_pier),1);
        
                seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0.10;
                seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 0.10;
                seff_NHM_CCN_flag_r   = seff_NHM_CCN_flag_r + 0.10;
        
            elseif NCCN_check > 0 && NCCN_check < 5 % <80% data missing (must interpolate)
                % interpolate over missing values
                get_CCN_for_interp = CCN_cloud_get_1hr(:,hr_idx);
                get_CCN_for_interp(isnan(get_CCN_for_interp)) = interp1(CCN_supersat_pier(~isnan(get_CCN_for_interp)), ...
                                                                        get_CCN_for_interp(~isnan(get_CCN_for_interp)), ...
                                                                        CCN_supersat_pier(isnan(get_CCN_for_interp)), ...
                                                                        'linear', 'extrap');
                NCCN_test_cloud = get_CCN_for_interp;
                replace_negs_idx = find(NCCN_test_cloud<0);
                for r = 1:length(replace_negs_idx)
                    NCCN_test_cloud(replace_negs_idx(r)) = rand(1,1); % zero-out negative  (or make really small)
                end
                seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0.11;
                seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 0.11;
                seff_NHM_CCN_flag_r   = seff_NHM_CCN_flag_r + 0.11;
        
            else % no data missing (don't need to interpolate)
                NCCN_test_cloud = CCN_cloud_get_1hr(:,hr_idx);
        
                seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0.0;
                seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 0.0;
                seff_NHM_CCN_flag_r   = seff_NHM_CCN_flag_r + 0.0;
        
            end % IF: checks amount of NCCN data in each spectra
    
    
            %%%%%%%%%%%%%%% Compute Extrapolated CCN Spectra %%%%%%%%%%%%%%%%%%
            CCN_supersat_pier_extrap_low = [0; CCN_supersat_pier'];
            CCN_supersat_pier_extrap_hi  = [CCN_supersat_pier'; 1.1'; 1.2'];
            NCCN_extrap_low              = [0; NCCN_test_cloud];
            NCCN_extrap_hi               = [NCCN_test_cloud; NaN; NaN];
        
            if all(isnan(NCCN_test_cloud))
            else    
                % compute exptrapolated NCCN (low)
                NCCN_add_low_interp = NCCN_extrap_low;
                NCCN_add_low_interp(isnan(NCCN_add_low_interp)) = interp1(CCN_supersat_pier_extrap_low(~isnan(NCCN_add_low_interp)), ...
                                                                          NCCN_add_low_interp(~isnan(NCCN_add_low_interp)), ...
                                                                          CCN_supersat_pier_extrap_low(isnan(NCCN_add_low_interp)), ...
                                                                          'linear', 'extrap'); 
                NCCN_extrap_low = NCCN_add_low_interp;
        
                % compute exptrapolated NCCN (high)
                NCCN_add_high_interp = NCCN_extrap_hi;
                NCCN_add_high_interp(isnan(NCCN_add_high_interp)) = interp1(CCN_supersat_pier_extrap_hi(~isnan(NCCN_add_high_interp)), ...
                                                                            NCCN_add_high_interp(~isnan(NCCN_add_high_interp)), ...
                                                                            CCN_supersat_pier_extrap_hi(isnan(NCCN_add_high_interp)), ...
                                                                            'linear', 'extrap'); 
                NCCN_extrap_hi = NCCN_add_high_interp;
            end % IF: check if there are CCN data to do extrapolations
            


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% NDROP & CCN %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
            if isnan(NDROP_cloud_get_1hr(hr_idx)) % no NDROP data available
                seff_CCN_NDROP_r      = NaN;
                seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 1;
        
            elseif all(isnan(NCCN_test_cloud)) % no CCN data available
                seff_CCN_NDROP_r      = NaN; 
                seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 2;
        
            elseif NDROP_cloud_get_1hr(hr_idx) < NCCN_test_cloud(1) % lower than CCN limit
                seff_CCN_NDROP_r = interp1(NCCN_extrap_low, ...
                                           CCN_supersat_pier_extrap_low, ...
                                           NDROP_cloud_get_1hr(hr_idx), ...
                                           'linear', 'extrap');
                if seff_CCN_NDROP_r < 0
                    seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 3.001;
                elseif seff_CCN_NDROP_r > 1.2
                    seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 3.002;
                else
                    seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 3;
                end
        
            elseif NDROP_cloud_get_1hr(hr_idx) > NCCN_test_cloud(end) % higher than CCN limit
                seff_CCN_NDROP_r = interp1(NCCN_extrap_hi, ...
                                           CCN_supersat_pier_extrap_hi, ...
                                           NDROP_cloud_get_1hr(hr_idx), ...
                                           'linear', 'extrap');
        
                if seff_CCN_NDROP_r < 0
                    seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 4.001;
                elseif seff_CCN_NDROP_r > 1.2
                    seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 4.002;
                else
                    seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 4;
                end
        
            else % within CCN limits
                seff_CCN_NDROP_r = interp1(NCCN_test_cloud, ...
                                           CCN_supersat_pier, ...
                                           NDROP_cloud_get_1hr(hr_idx), ...
                                          'linear', 'extrap');
        
                seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0;
        
                if seff_CCN_NDROP_r < 0
                    seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0.001;
                elseif seff_CCN_NDROP_r > 1.2
                    seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0.002;
                else
                    seff_CCN_NDROP_flag_r = seff_CCN_NDROP_flag_r + 0;
                end
        
            end % IF: CCN+FM supersaturation conditions
    
    
    
           % save data
           seff_CCN_NDROP_SoledadCloud_1hr      = [seff_CCN_NDROP_SoledadCloud_1hr seff_CCN_NDROP_r];
           seff_CCN_NDROP_flag_SoledadCloud_1hr = [seff_CCN_NDROP_flag_SoledadCloud_1hr round(seff_CCN_NDROP_flag_r,3)];
           

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FM120 & CCN %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
            if isnan(FM120_Nd_cloud_get_1hr(hr_idx)) % no NDROP data available
                seff_CCN_FM120_r      = NaN;
                seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 1;
        
            elseif all(isnan(NCCN_test_cloud)) % no CCN data available
                seff_CCN_FM120_r      = NaN; 
                seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 2;
        
            elseif FM120_Nd_cloud_get_1hr(hr_idx) < NCCN_test_cloud(1) % lower than CCN limit
                seff_CCN_FM120_r = interp1(NCCN_extrap_low, ...
                                           CCN_supersat_pier_extrap_low, ...
                                           FM120_Nd_cloud_get_1hr(hr_idx), ...
                                           'linear', 'extrap');
                if seff_CCN_FM120_r < 0
                    seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 3.001;
                elseif seff_CCN_FM120_r > 1.2
                    seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 3.002;
                else
                    seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 3;
                end
        
            elseif FM120_Nd_cloud_get_1hr(hr_idx) > NCCN_test_cloud(end) % higher than CCN limit
                seff_CCN_FM120_r = interp1(NCCN_extrap_hi, ...
                                           CCN_supersat_pier_extrap_hi, ...
                                           FM120_Nd_cloud_get_1hr(hr_idx), ...
                                           'linear', 'extrap');
        
                if seff_CCN_FM120_r < 0
                    seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 4.001;
                elseif seff_CCN_FM120_r > 1.2
                    seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 4.002;
                else
                    seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 4;
                end
        
            else % within CCN limits
                seff_CCN_FM120_r = interp1(NCCN_test_cloud, ...
                                           CCN_supersat_pier, ...
                                           FM120_Nd_cloud_get_1hr(hr_idx), ...
                                          'linear', 'extrap');
        
                seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 0;
        
                if seff_CCN_FM120_r < 0
                    seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 0.001;
                elseif seff_CCN_NDROP_r > 1.2
                    seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 0.002;
                else
                    seff_CCN_FM120_flag_r = seff_CCN_FM120_flag_r + 0;
                end
        
            end % IF: CCN+FM supersaturation conditions
    
    
    
           % save data
           seff_CCN_FM120_SoledadCloud_1hr      = [seff_CCN_FM120_SoledadCloud_1hr seff_CCN_FM120_r];
           seff_CCN_FM120_flag_SoledadCloud_1hr = [seff_CCN_FM120_flag_SoledadCloud_1hr round(seff_CCN_FM120_flag_r,3)];
           


           %%%%%%%%%%%%%%%%%% SAVE DATA USED FOR RETRIEVAL %%%%%%%%%%%%%%%%%%%%%%%%
           NCCN_test_cloud_out_SoledadCloud_1hr              = [NCCN_test_cloud_out_SoledadCloud_1hr NCCN_test_cloud];
           NCCN_spectra_cloud_out_SoledadCloud_1hr           = [NCCN_spectra_cloud_out_SoledadCloud_1hr CCN_cloud_get_1hr(hr_idx)];
           NDROP_cloud_out_SoledadCloud_1hr                  = [NDROP_cloud_out_SoledadCloud_1hr NDROP_cloud_get_1hr(hr_idx)];
           CCN_supersat_pier_extrap_low_out_SoledadCloud_1hr = [CCN_supersat_pier_extrap_low_out_SoledadCloud_1hr CCN_supersat_pier_extrap_low];
           CCN_supersat_pier_extrap_hi_out_SoledadCloud_1hr  = [CCN_supersat_pier_extrap_hi_out_SoledadCloud_1hr CCN_supersat_pier_extrap_hi];
           NCCN_extrap_low_out_SoledadCloud_1hr              = [NCCN_extrap_low_out_SoledadCloud_1hr NCCN_extrap_low];
           NCCN_extrap_hi_out_SoledadCloud_1hr               = [NCCN_extrap_hi_out_SoledadCloud_1hr NCCN_extrap_hi];
 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%% Hoppel Minimum Number & CCN Supersaturation %%%%%%%%%%%%%%


            if isnan(Pier_NHM_cloud_get_1hr(hr_idx)) % no NHM data available
                seff_NHM_CCN_r      = NaN;
                seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 1;

            elseif all(isnan(NCCN_test_cloud)) % no CCN data available
                seff_NHM_CCN_r      = NaN; 
                seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 2;

            elseif Pier_NHM_cloud_get_1hr(hr_idx) < NCCN_test_cloud(1) % lower than CCN limit
                seff_NHM_CCN_r = interp1(NCCN_extrap_low, ...
                                         CCN_supersat_pier_extrap_low, ...
                                         Pier_NHM_cloud_get_1hr(hr_idx), ...
                                         'linear', 'extrap');
                if seff_NHM_CCN_r < 0
                    seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 3.001;
                elseif seff_NHM_CCN_r > 1.2
                    seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 3.002;
                else
                    seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 3;
                end

            elseif Pier_NHM_cloud_get_1hr(hr_idx) > NCCN_test_cloud(end) % higher than CCN limit
                seff_NHM_CCN_r = interp1(NCCN_extrap_hi, ...
                                         CCN_supersat_pier_extrap_hi, ...
                                         Pier_NHM_cloud_get_1hr(hr_idx), ...
                                         'linear', 'extrap');

                if seff_NHM_CCN_r < 0
                    seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 4.001;
                elseif seff_NHM_CCN_r > 1.2
                    seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 4.002;
                else
                    seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 4;
                end

            else % within CCN limits
                seff_NHM_CCN_r = interp1(NCCN_test_cloud, ...
                                         CCN_supersat_pier, ...
                                         Pier_NHM_cloud_get_1hr(hr_idx), ...
                                         'linear', 'extrap');

                seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 0;

                if seff_NHM_CCN_r < 0
                    seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 0.001;
                elseif seff_NHM_CCN_r > 1.2
                    seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 0.002;
                else
                    seff_NHM_CCN_flag_r = seff_NHM_CCN_flag_r + 0;
                end

            end % IF: NHM+CCN supersaturation conditions


           % save data
           seff_NHM_CCN_SoledadCloud_1hr       = [seff_NHM_CCN_SoledadCloud_1hr seff_NHM_CCN_r];
           seff_NHM_CCN_flag_SoledadCloud_1hr  = [seff_NHM_CCN_flag_SoledadCloud_1hr round(seff_NHM_CCN_flag_r,3)];



        end % FOR: Loop through hourly data



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%% Retrievals for 5-min Data  %%%%%%%%%%%%%%%%%%%%%%%%%%    
        
        for min5_idx = 1:length(time_cloud_get_5min)

            
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%% Hoppel Minimum Diameter & Kappa (Pier)  %%%%%%%%%%%%%%%%%%
% 
%             % set flag to zero initially
%             seff_DHM_kappa_flag_r = 0.00;
% 
% 
%            if isnan(Pier_DHM_cloud_get_5min(min5_idx))
%                seff_DHM_kappa_r      = NaN;
%                seff_DHM_kappa_flag_r = 1.0;
%            elseif isnan(Pier_kappa_cloud_get_5min(min5_idx))
%                seff_DHM_kappa_r      = NaN;
%                seff_DHM_kappa_flag_r = 1.0;
%            else
%                seff_DHM_kappa_r = kappakohler(NaN, ...
%                                               Pier_DHM_cloud_get_5min(min5_idx), ...
%                                               Pier_kappa_cloud_get_5min(min5_idx), ...
%                                               1);
%                seff_DHM_kappa_flag_r = 0.0;
%                if seff_DHM_kappa_r < 0
%                    seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0.001;
%                elseif seff_DHM_kappa_r > 1.2
%                    seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0.002;
%                 else
%                    seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0;
%                 end
%            end
% 
%            % concatenate data
%            seff_DHM_kappa_SoledadCloud_5min      = [seff_DHM_kappa_SoledadCloud_5min seff_DHM_kappa_r];
%            seff_DHM_kappa_flag_SoledadCloud_5min = [seff_DHM_kappa_flag_SoledadCloud_5min round(seff_DHM_kappa_flag_r,3)];
% 
    

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%% PreCloud PNSD, NDROP, and Kappa (Pier) %%%%%%%%%%%%%%%%%%%

            % set flag to zero initially
            seff_PSD_Nd_kappa_SoledadPreCloud_flag_r = 0.00;


           if all(isnan(Pier_SMPS_NSD_precloud(:,i))) % no PNSD
               seff_PSD_Nd_kappa_SoledadPreCloud_r      = NaN;
               seff_PSD_Nd_kappa_SoledadPreCloud_flag_r = 1.0;
           elseif isnan(Pier_kappa_precloud(:,i)) % no kappa
               seff_PSD_Nd_kappa_SoledadPreCloud_r      = NaN;
               seff_PSD_Nd_kappa_SoledadPreCloud_flag_r = 1.0;
           elseif isnan(NDROP_cloud_get_5min(min5_idx)) % Nd
               seff_PSD_Nd_kappa_SoledadPreCloud_r      = NaN;
               seff_PSD_Nd_kappa_SoledadPreCloud_flag_r = 1.0;
           else


               % flip the dry PNSD diameter and convert to meters
               Ddpre = flip(Pier_SMPS_d_mid);

               PSDpre_int         = NaN(length(Pier_SMPS_d_mid),1);
               AeroIntpre_Nd_diff = NaN(length(Pier_SMPS_d_mid),1);

               % loop through each SMPS diameter
                for PSDloop = 1:length(Pier_SMPS_d_mid)-1

                    % integrate from largest diameter downwards
                    PSDpre_int(PSDloop,:) = nansum(Pier_SMPS_NSD_precloud(end-PSDloop:end,i),1);

                    if PSDpre_int(PSDloop,:) == 0 % don't do difference if no value
                        AeroIntpre_Nd_diff(PSDloop) = NaN;
                    else
                        % calculate difference between integrated PSD
                        % (AeroInt) and total Nd
                        AeroIntpre_Nd_diff(PSDloop) = abs(PSDpre_int(PSDloop) - NDROP_cloud_get_5min(min5_idx));
                    end

                end    

                % find dry diamter integration that is closest to
                % Nd (total): assuming minimum difference                        
                AeroIntpre_Nd_match = find(AeroIntpre_Nd_diff == ...
                                           nanmin(AeroIntpre_Nd_diff), ...
                                           1, 'first');


                % calculate supersaturaton
                seff_PSD_Nd_kappa_SoledadPreCloud_r = kappakohler(NaN, ...
                                                                  Ddpre(AeroIntpre_Nd_match), ...
                                                                  Pier_kappa_precloud(:,i), ...
                                                                  1);
                

                if seff_PSD_Nd_kappa_SoledadPreCloud_r < 0
                   seff_PSD_Nd_kappa_SoledadPreCloud_flag_r = seff_PSD_Nd_kappa_SoledadPreCloud_flag_r + 0.001;
                elseif seff_PSD_Nd_kappa_SoledadPreCloud_r > 1.2
                   seff_PSD_Nd_kappa_SoledadPreCloud_flag_r = seff_PSD_Nd_kappa_SoledadPreCloud_flag_r + 0.002;
                else
                   seff_PSD_Nd_kappa_SoledadPreCloud_flag_r = seff_PSD_Nd_kappa_SoledadPreCloud_flag_r + 0;
                end

           end

           % save data
           seff_PSD_Nd_kappa_SoledadPreCloud_5min      = [seff_PSD_Nd_kappa_SoledadPreCloud_5min, seff_PSD_Nd_kappa_SoledadPreCloud_r];
           seff_PSD_Nd_kappa_flag_SoledadPreCloud_5min = [seff_PSD_Nd_kappa_flag_SoledadPreCloud_5min, seff_PSD_Nd_kappa_SoledadPreCloud_flag_r];


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%% NDROP & CCN (precloud) %%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The first part of this could get moved to out of the 5-min loop, b/c it 
% will be run every single iteration, but for cleanliness I'm leaving it in
% here. 

            % set flags to zero initially
            seff_CCN_NDROP_precloud_flag_r = 0.00;

            % Check how much data available in each spectra
            NCCN_check_precloud = sum(isnan(CCN_precloud(:,i)));

            %%%%%%%% CHECKING NCCN DATA, interpolating if needed %%%%%%%%%%
            if NCCN_check_precloud > 4 % 80+% data is missing, cannot be used for retrieval
                NCCN_test_precloud = NaN(length(CCN_supersat_pier),1);

                seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 0.10;

            elseif NCCN_check_precloud > 0 && NCCN_check_precloud < 5 % <80% data missing (must interpolate)
                % interpolate over missing values
                get_CCN_for_interp_precloud = CCN_precloud(:,i);
                get_CCN_for_interp_precloud(isnan(get_CCN_for_interp_precloud)) = interp1(CCN_supersat_pier(~isnan(get_CCN_for_interp_precloud)), ...
                                                                                          get_CCN_for_interp_precloud(~isnan(get_CCN_for_interp_precloud)), ...
                                                                                          CCN_supersat_pier(isnan(get_CCN_for_interp_precloud)), ...
                                                                                          'linear', 'extrap');
                NCCN_test_precloud = get_CCN_for_interp_precloud;
                replace_negs_idx_precloud = find(NCCN_test_precloud<0);
                for r = 1:length(replace_negs_idx_precloud)
                    NCCN_test_precloud(replace_negs_idx_precloud(r)) = rand(1,1); % zero-out negative  (or make really small)
                end
                seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 0.11;

            else % no data missing (don't need to interpolate)
                NCCN_test_precloud = CCN_precloud(:,i);

                seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 0.0;

            end % IF: checks amount of NCCN data in each spectra


            %%%%%%%%%%%%%%% Compute Extrapolated CCN Spectra %%%%%%%%%%%%%%%%%%
            CCN_supersat_pier_extrap_low = [0; CCN_supersat_pier'];
            CCN_supersat_pier_extrap_hi  = [CCN_supersat_pier'; 1.1'; 1.2'];
            NCCN_extrap_low_precloud     = [0; NCCN_test_precloud];
            NCCN_extrap_hi_precloud      = [NCCN_test_precloud; NaN; NaN];

            if all(isnan(NCCN_test_precloud))
            else    
                % compute exptrapolated NCCN (low)
                NCCN_add_low_interp_precloud = NCCN_extrap_low_precloud;
                NCCN_add_low_interp_precloud(isnan(NCCN_add_low_interp_precloud)) = interp1(CCN_supersat_pier_extrap_low(~isnan(NCCN_add_low_interp_precloud)), ...
                                                                          NCCN_add_low_interp_precloud(~isnan(NCCN_add_low_interp_precloud)), ...
                                                                          CCN_supersat_pier_extrap_low(isnan(NCCN_add_low_interp_precloud)), ...
                                                                          'linear', 'extrap'); 
                NCCN_extrap_low_precloud = NCCN_add_low_interp_precloud;

                % compute exptrapolated NCCN (high)
                NCCN_add_high_interp_precloud = NCCN_extrap_hi_precloud;
                NCCN_add_high_interp_precloud(isnan(NCCN_add_high_interp_precloud)) = interp1(CCN_supersat_pier_extrap_hi(~isnan(NCCN_add_high_interp_precloud)), ...
                                                                            NCCN_add_high_interp_precloud(~isnan(NCCN_add_high_interp_precloud)), ...
                                                                            CCN_supersat_pier_extrap_hi(isnan(NCCN_add_high_interp_precloud)), ...
                                                                            'linear', 'extrap'); 
                NCCN_extrap_hi_precloud = NCCN_add_high_interp_precloud;
            end % IF: check if there are CCN data to do extrapolations



            % set flag to zero initially
            seff_CCN_NDROP_precloud_flag_r = 0.00;

            if isnan(NDROP_cloud_get_5min(min5_idx)) % no NDROP data available
                seff_CCN_NDROP_precloud_r      = NaN;
                seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 1;

            elseif all(isnan(NCCN_test_precloud)) % no CCN data available
                seff_CCN_NDROP_precloud_r      = NaN; 
                seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 2;

            elseif NDROP_cloud_get_5min(min5_idx) < NCCN_test_precloud(1) % lower than CCN limit
                seff_CCN_NDROP_precloud_r = interp1(NCCN_extrap_low_precloud, ...
                                                    CCN_supersat_pier_extrap_low, ...
                                                    NDROP_cloud_get_5min(min5_idx), ...
                                                    'linear', 'extrap');
                if seff_CCN_NDROP_precloud_r < 0
                    seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 3.001;
                elseif seff_CCN_NDROP_precloud_r > 1.2
                    seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 3.002;
                else
                    seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 3;
                end

            elseif NDROP_cloud_get_5min(min5_idx) > NCCN_test_precloud(end) % higher than CCN limit
                    seff_CCN_NDROP_precloud_r = interp1(NCCN_extrap_hi_precloud, ...
                                                         CCN_supersat_pier_extrap_hi, ...
                                                         NDROP_cloud_get_5min(min5_idx), ...
                                                        'linear', 'extrap');

                if seff_CCN_NDROP_precloud_r < 0
                    seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 4.001;
                elseif seff_CCN_NDROP_precloud_r > 1.2
                    seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 4.002;
                else
                    seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 4;
                end

            else % within CCN limits
                seff_CCN_NDROP_precloud_r = interp1(NCCN_test_precloud, ...
                                                   CCN_supersat_pier, ...
                                                   NDROP_cloud_get_5min(min5_idx), ...
                                                  'linear', 'extrap');

                seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 0;

                if seff_CCN_NDROP_precloud_r < 0
                    seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 0.001;
                elseif seff_CCN_NDROP_precloud_r > 1.2
                    seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 0.002;
                else
                    seff_CCN_NDROP_precloud_flag_r = seff_CCN_NDROP_precloud_flag_r + 0;
                end

            end % IF: CCN+FM supersaturation conditions



           % save data
           seff_CCN_NDROP_SoledadPreCloud_5min      = [seff_CCN_NDROP_SoledadPreCloud_5min seff_CCN_NDROP_precloud_r];
           seff_CCN_NDROP_flag_SoledadPreCloud_5min = [seff_CCN_NDROP_flag_SoledadPreCloud_5min round(seff_CCN_NDROP_precloud_flag_r,3)];


           %%%%%%%%%%%%%%%%%% SAVE DATA USED FOR RETRIEVAL %%%%%%%%%%%%%%%%%%%%%%%%
           NCCN_test_cloud_out_SoledadPreCloud_5min    = [NCCN_test_cloud_out_SoledadPreCloud_5min NCCN_test_precloud];
           NCCN_spectra_cloud_out_SoledadPreCloud_5min = [NCCN_spectra_cloud_out_SoledadPreCloud_5min CCN_precloud(:,i)];
           NDROP_cloud_out_SoledadPreCloud_5min        = [NDROP_cloud_out_SoledadPreCloud_5min NDROP_cloud_get_5min(min5_idx)];
           NCCN_extrap_low_out_SoledadPreCloud_5min    = [NCCN_extrap_low_out_SoledadPreCloud_5min NCCN_extrap_low_precloud];
           NCCN_extrap_hi_out_SoledadPreCloud_5min     = [NCCN_extrap_hi_out_SoledadPreCloud_5min NCCN_extrap_hi_precloud];



% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%% Dry PNSD & FM120 (Wang et al., 2025) %%%%%%%%%%%%%%%%%%%%%
% 
%             % initalize flag as 0
%             seff_Wang25_flag_r = 0.000;
% 
% 
%             % kappa-Kohler constants (Seinfeld & Pandis, 2016)
%             sig = 0.0728;       % surface tension of pure water (N/m^2)
%             Mw  = 18 * (1e-3);  % molecular weight of water (kg/mol)
%             R   = 8.314;        % universal gas constant (J/mol/K)
%             rho = 1e3;          % density of water (kg/m^3)
%             T   = 298.15;       % abs olute temperature (K)        
%             A   = ( (4 * sig * Mw) / (rho * R * T) ); % A term consolidation
% 
% 
%             % if all(isnan(Pier_SMPS_NSD_cloud_get),'all') || isnan(Pier_kappa_cloud_get) % || all(isnan(FM_DSD_TE_haze_get_5min),'all')
%             % 
%             %     seff_Wang25_r = NaN;
%             %     seff_Wang25_flag_r = 10.000;
%             % 
%             % else
%                 % flip the dry PNSD diameter and convert to meters
%                 Dd = flip(Pier_SMPS_d_mid) ./ (1e6);
% 
%                 % create empty matrices for filling
%                 PSD_int = NaN(length(Pier_SMPS_d_mid), 1);
%                 Dc       = NaN(length(Pier_SMPS_d_mid), 1);
% 
%                 % loop through each SMPS diameter
%                 for PSDloop = 1:length(Pier_SMPS_d_mid)-1
% 
%                     % integrate from largest diameter downwards
%                     PSD_int(PSDloop,:) = nansum(Pier_SMPS_NSD_cloud_get_5min(end-PSDloop:end,min5_idx),1);
% 
%                     % EQ. (10) Wang et al. (2025)
%                     Dc(PSDloop,:) = sqrt((3 .* Pier_kappa_cloud_get_5min(min5_idx) .* (Dd(PSDloop).^(3))) ./ A) .* (1e6);
% 
%                 end    
%                 PSD_int(PSD_int==0) = -999; % remove where sum results in a zero value
% 
% 
%             % empty matrices to be filled (if conditions met)
%             Dc_FMidx                = NaN(size(Dc,1), 1);
%             FM_int                  = NaN(size(Dc,1), 1);
%             AeroInt_NdInt_diff      = NaN(size(Dc,1), 1);
%             AeroInt_Nd_diff         = NaN(size(Dc,1), 1);
%             AeroInt_NdInt_match     = NaN(size(Dc,1), 1);
%             % AeroInt_Nd_match        = NaN(1, size(Dc_5min,2));
%             % AeroInt_Nd_Dc           = NaN(1, size(Dc_5min,2));
%             % AeroInt_Nd_Ddc          = NaN(1, size(Dc_5min,2));
%             % seff_Wang25_5min_r      = NaN(1, size(Dc_5min,2));
%             % seff_Wang25_flag_5min_r = NaN(1, size(Dc_5min,2));
% 
% 
%             for Dcloop = 1:size(Dc,1) % loops through Dd/Dc diamters
% 
%                 % calculate difference between integrated SMPS
%                 % (AeroInt) and total Nd
%                 AeroInt_Nd_diff(Dcloop) = abs(PSD_int(Dcloop) - NDROP_cloud_get_5min(min5_idx));
% 
%                 if all(isnan(FM120_DSD_cloud_get_5min(:,min5_idx)))
% 
%                 else
%                     % find closest FM diameter match
%                     findDcidx = find(Dc(Dcloop) >= FM120_d_mid, 1, 'last')+1; 
% 
%                     if isempty(findDcidx) % doesn't find matching diameter
%                         FM_int(Dcloop) = NaN;
% 
%                     elseif findDcidx > length(FM120_d_mid) % identified index outside of FM diameter range
%                         FM_int(Dcloop) = NaN;
% 
%                     % elseif findDcidx < FM_d_cut % less than theoretical CVI cut
%                     %     FM_int(Dcloop, :) = NaN;
% 
%                     else
%                         Dc_FMidx(Dcloop) = findDcidx; % grab what the diameter index is 
% 
%                         % integrate (really sum because dN) DSD from Dc
%                         % to end of distribution
%                         FM_int(Dcloop) = nansum(FM120_DSD_cloud_get_5min(Dc_FMidx(Dcloop):end));
% 
%                         % calculate difference between integrated SMPS
%                         % (AeroInt) and integrated Nd (NdInt)
%                         AeroInt_NdInt_diff(Dcloop) = abs(PSD_int(Dcloop) - FM_int(Dcloop));
% 
%                     end % IF: diameter find index
% 
%                 end % IF: check if there is a FM DSD
% 
%             end % FOR: looping through Dd/Dc diameters
% 
% 
%             % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%             % %%% Added this line because sometimes the whole
%             % %%% vector is zeros for AeroInt_NdInt_diff. %%%%%%%
%             % AeroInt_NdInt_diff(isnan(AeroInt_NdInt_diff(:,min5loop)),min5loop) = -999;
%             % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% 
%             % % find the best agreement (lowest difference)
%             % % between AeroInt and NdInt
%             % AeroInt_NdInt_match(min5loop) = find(AeroInt_NdInt_diff(:,min5loop) == ...
%             %                                      nanmin(AeroInt_NdInt_diff(:,min5loop)), ...
%             %                                      1, 'first');
%             % 
%             % % minimum difference between AeroInt and NdInt
%             % AeroInt_NdInt_mindff = nanmin(AeroInt_NdInt_diff(:,min5loop));
%             % 
%             % % threshold for minimum difference
%             % thresh_diff          = 0.1;
%             % AeroInt_NdInt_thresh = FM_int_5min(AeroInt_NdInt_match(min5loop), min5loop) .* 0.1;
%             % 
%             % % get the critical droplet activation diameter
%             % AeroInt_NdInt_Dc(min5loop) = Dc_5min(AeroInt_NdInt_match(min5loop),min5loop) .* (1e-6);
% 
%             % find dry diamter integration that is closest to
%             % Nd (total): assuming minimum difference                        
%             AeroInt_Nd_match = find(AeroInt_Nd_diff == ...
%                                     nanmin(AeroInt_Nd_diff), ...
%                                     1, 'first');
% 
%             % get the dry diameter that matches Nd from
%             % integration
%             AeroInt_Nd_Ddc = Dd(AeroInt_Nd_match) .* (1e6);
% 
%             % select which supersaturation to retrieve 
%             % if AeroInt_NdInt_mindff > AeroInt_NdInt_thresh
%             %     if isnan(kappa_cloud_get_5min(min5loop))
%             %         seff_Wang25_5min_r      = NaN;
%             %         seff_Wang25_flag_5min_r = 1.100;
%             %     else
%                     if isempty(AeroInt_Nd_Ddc)
%                         seff_Wang25_r      = NaN;
%                         seff_Wang25_flag_r = 8.000;
%                     else
%                         % minimum difference is too large; likely
%                         % suggests higher supersaturation than
%                         % retrievable from FM. Uses EQ 2 from Wang et
%                         % al. (2025), which kappa-kohler param.
%                         seff_Wang25_r = kappakohler(NaN, ...
%                                                     AeroInt_Nd_Ddc, ...
%                                                     Pier_kappa_cloud_get_5min(min5_idx), ...
%                                                     1);
%                         seff_Wang25_flag_r = 0.000;
%                     end
%                 % end
%             % else 
%                 % solves for supersaturation using Wang et al.
%                 % (2019) parameterization (EQ 4) based on
%                 % kappa-kohler
%                 % seff_Wang25_5min_r(min5loop)      = (200 * A) / ...
%                 %                                     (3 * AeroInt_Nd_Dc(min5loop));
%                 % seff_Wang25_flag_5min_r(min5loop) = 1.000;
%             % end
% 
%         % end
% 
%                 if seff_Wang25_r < 0
%                    seff_Wang25_flag_r = seff_Wang25_flag_r + 0.001;
%                 elseif seff_Wang25_r > 1.2
%                    seff_Wang25_flag_r = seff_Wang25_flag_r + 0.002;
%                 else
%                    seff_Wang25_flag_r = seff_Wang25_flag_r + 0;
%                 end
% 
% 
%             % save data
%             seff_Wang25_SoledadCloud_5min      = [seff_Wang25_SoledadCloud_5min seff_Wang25_r];
%             seff_Wang25_flag_SoledadCloud_5min = [seff_Wang25_flag_SoledadCloud_5min seff_Wang25_flag_r];


        end % FOR: Loop through 5-min data



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%% Retrievals for 30-min Data  %%%%%%%%%%%%%%%%%%%%%%%% 

        for min30_idx = 1:length(time_cloud_get_30min)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%% Hoppel Minimum Diameter & Kappa (Pier)  %%%%%%%%%%%%%%%%%%
    
            % set flag to zero initially
            seff_DHM_kappa_flag_r = 0.00;


           if isnan(Pier_DHM_cloud_get_30min(min30_idx))
               seff_DHM_kappa_r      = NaN;
               seff_DHM_kappa_flag_r = 1.0;
           elseif isnan(Pier_kappa_cloud_get_30min(min30_idx))
               seff_DHM_kappa_r      = NaN;
               seff_DHM_kappa_flag_r = 1.0;
           else
               seff_DHM_kappa_r = kappakohler(NaN, ...
                                              Pier_DHM_cloud_get_30min(min30_idx), ...
                                              Pier_kappa_cloud_get_30min(min30_idx), ...
                                              1);
               seff_DHM_kappa_flag_r = 0.0;
               if seff_DHM_kappa_r < 0
                   seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0.001;
               elseif seff_DHM_kappa_r > 1.2
                   seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0.002;
                else
                   seff_DHM_kappa_flag_r = seff_DHM_kappa_flag_r + 0;
                end
           end
    
           % concatenate data
           seff_DHM_kappa_SoledadCloud_30min      = [seff_DHM_kappa_SoledadCloud_30min seff_DHM_kappa_r];
           seff_DHM_kappa_flag_SoledadCloud_30min = [seff_DHM_kappa_flag_SoledadCloud_30min round(seff_DHM_kappa_flag_r,3)];
                




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%% Dry PNSD & FM120 (Wang et al., 2025) %%%%%%%%%%%%%%%%%%%%%

            % initalize flag as 0
            seff_Wang25_flag_r = 0.000;


            % kappa-Kohler constants (Seinfeld & Pandis, 2016)
            sig = 0.0728;       % surface tension of pure water (N/m^2)
            Mw  = 18 * (1e-3);  % molecular weight of water (kg/mol)
            R   = 8.314;        % universal gas constant (J/mol/K)
            rho = 1e3;          % density of water (kg/m^3)
            T   = 298.15;       % abs olute temperature (K)        
            A   = ( (4 * sig * Mw) / (rho * R * T) ); % A term consolidation


            % if all(isnan(Pier_SMPS_NSD_cloud_get),'all') || isnan(Pier_kappa_cloud_get) % || all(isnan(FM_DSD_TE_haze_get_5min),'all')
            % 
            %     seff_Wang25_r = NaN;
            %     seff_Wang25_flag_r = 10.000;
            % 
            % else
                % flip the dry PNSD diameter and convert to meters
                Dd = flip(Pier_SMPS_d_mid) ./ (1e6);
    
                % create empty matrices for filling
                PSD_int = NaN(length(Pier_SMPS_d_mid), 1);
                Dc       = NaN(length(Pier_SMPS_d_mid), 1);
    
                % loop through each SMPS diameter
                for PSDloop = 1:length(Pier_SMPS_d_mid)-1
    
                    % integrate from largest diameter downwards
                    PSD_int(PSDloop,:) = nansum(Pier_SMPS_NSD_cloud_get_30min(end-PSDloop:end,min30_idx),1);
    
                    % EQ. (10) Wang et al. (2025)
                    Dc(PSDloop,:) = sqrt((3 .* Pier_kappa_cloud_get_30min(min30_idx) .* (Dd(PSDloop).^(3))) ./ A) .* (1e6);
    
                end    
                PSD_int(PSD_int==0) = -999; % remove where sum results in a zero value


            % empty matrices to be filled (if conditions met)
            Dc_FMidx                = NaN(size(Dc,1), 1);
            FM_int                  = NaN(size(Dc,1), 1);
            AeroInt_NdInt_diff      = NaN(size(Dc,1), 1);
            AeroInt_Nd_diff         = NaN(size(Dc,1), 1);
            AeroInt_NdInt_match     = NaN(size(Dc,1), 1);
            % AeroInt_Nd_match        = NaN(1, size(Dc_5min,2));
            % AeroInt_Nd_Dc           = NaN(1, size(Dc_5min,2));
            % AeroInt_Nd_Ddc          = NaN(1, size(Dc_5min,2));
            % seff_Wang25_5min_r      = NaN(1, size(Dc_5min,2));
            % seff_Wang25_flag_5min_r = NaN(1, size(Dc_5min,2));


            for Dcloop = 1:size(Dc,1) % loops through Dd/Dc diamters
    
                % calculate difference between integrated SMPS
                % (AeroInt) and total Nd
                AeroInt_Nd_diff(Dcloop) = abs(PSD_int(Dcloop) - NDROP_cloud_get_30min(min30_idx));
    
                if all(isnan(FM120_DSD_cloud_get_30min(:,min30_idx)))
    
                else
                    % find closest FM diameter match
                    findDcidx = find(Dc(Dcloop) >= FM120_d_mid, 1, 'last')+1; 
    
                    if isempty(findDcidx) % doesn't find matching diameter
                        FM_int(Dcloop) = NaN;
    
                    elseif findDcidx > length(FM120_d_mid) % identified index outside of FM diameter range
                        FM_int(Dcloop) = NaN;
    
                    % elseif findDcidx < FM_d_cut % less than theoretical CVI cut
                    %     FM_int(Dcloop, :) = NaN;
    
                    else
                        Dc_FMidx(Dcloop) = findDcidx; % grab what the diameter index is 
    
                        % integrate (really sum because dN) DSD from Dc
                        % to end of distribution
                        FM_int(Dcloop) = nansum(FM120_DSD_cloud_get_30min(Dc_FMidx(Dcloop):end));
    
                        % calculate difference between integrated SMPS
                        % (AeroInt) and integrated Nd (NdInt)
                        AeroInt_NdInt_diff(Dcloop) = abs(PSD_int(Dcloop) - FM_int(Dcloop));
    
                    end % IF: diameter find index
    
                end % IF: check if there is a FM DSD
    
            end % FOR: looping through Dd/Dc diameters


            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % %%% Added this line because sometimes the whole
            % %%% vector is zeros for AeroInt_NdInt_diff. %%%%%%%
            % AeroInt_NdInt_diff(isnan(AeroInt_NdInt_diff(:,min5loop)),min5loop) = -999;
            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    
            % % find the best agreement (lowest difference)
            % % between AeroInt and NdInt
            % AeroInt_NdInt_match(min5loop) = find(AeroInt_NdInt_diff(:,min5loop) == ...
            %                                      nanmin(AeroInt_NdInt_diff(:,min5loop)), ...
            %                                      1, 'first');
            % 
            % % minimum difference between AeroInt and NdInt
            % AeroInt_NdInt_mindff = nanmin(AeroInt_NdInt_diff(:,min5loop));
            % 
            % % threshold for minimum difference
            % thresh_diff          = 0.1;
            % AeroInt_NdInt_thresh = FM_int_5min(AeroInt_NdInt_match(min5loop), min5loop) .* 0.1;
            % 
            % % get the critical droplet activation diameter
            % AeroInt_NdInt_Dc(min5loop) = Dc_5min(AeroInt_NdInt_match(min5loop),min5loop) .* (1e-6);
    
            % find dry diamter integration that is closest to
            % Nd (total): assuming minimum difference                        
            AeroInt_Nd_match = find(AeroInt_Nd_diff == ...
                                    nanmin(AeroInt_Nd_diff), ...
                                    1, 'first');
    
            % get the dry diameter that matches Nd from
            % integration
            AeroInt_Nd_Ddc = Dd(AeroInt_Nd_match) .* (1e6);
    
            % select which supersaturation to retrieve 
            % if AeroInt_NdInt_mindff > AeroInt_NdInt_thresh
            %     if isnan(kappa_cloud_get_5min(min5loop))
            %         seff_Wang25_5min_r      = NaN;
            %         seff_Wang25_flag_5min_r = 1.100;
            %     else
                    if isempty(AeroInt_Nd_Ddc)
                        seff_Wang25_r      = NaN;
                        seff_Wang25_flag_r = 8.000;
                    else
                        % minimum difference is too large; likely
                        % suggests higher supersaturation than
                        % retrievable from FM. Uses EQ 2 from Wang et
                        % al. (2025), which kappa-kohler param.
                        seff_Wang25_r = kappakohler(NaN, ...
                                                    AeroInt_Nd_Ddc, ...
                                                    Pier_kappa_cloud_get_30min(min30_idx), ...
                                                    1);
                        seff_Wang25_flag_r = 0.000;
                    end
                % end
            % else 
                % solves for supersaturation using Wang et al.
                % (2019) parameterization (EQ 4) based on
                % kappa-kohler
                % seff_Wang25_5min_r(min5loop)      = (200 * A) / ...
                %                                     (3 * AeroInt_Nd_Dc(min5loop));
                % seff_Wang25_flag_5min_r(min5loop) = 1.000;
            % end
    
        % end

                if seff_Wang25_r < 0
                   seff_Wang25_flag_r = seff_Wang25_flag_r + 0.001;
                elseif seff_Wang25_r > 1.2
                   seff_Wang25_flag_r = seff_Wang25_flag_r + 0.002;
                else
                   seff_Wang25_flag_r = seff_Wang25_flag_r + 0;
                end
    
    
            % save data
            seff_Wang25_SoledadCloud_30min      = [seff_Wang25_SoledadCloud_30min seff_Wang25_r];
            seff_Wang25_flag_SoledadCloud_30min = [seff_Wang25_flag_SoledadCloud_30min seff_Wang25_flag_r];



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%% Abdul-Razzak and Ghan (2000) %%%%%%%%%%%%%%%%%%%%%%%

            % volume-weighted coarse-mode kappa
            kappa_sea_salt = 1.1; % (Zieger et al., 2017)
            kappa_dust     = 0.03; % (Koehler et al., 2009)
            f_sea_salt     = 0.75;
            f_dust         = 0.25;
            rho_sea_salt   = 2.15; % (Zieger et al., 2017)  
            rho_dust       = 2.6; % (Berta)       
            eps_ss         = (f_sea_salt ./ rho_sea_salt) ./ ...
                             ((f_sea_salt ./ rho_sea_salt) + (f_dust ./ rho_dust));
            eps_dust       = (f_dust ./ rho_dust) ./ ...
                             ((f_sea_salt ./ rho_sea_salt) + (f_dust ./ rho_dust));
            kappa_SeaSalt_Dust_mix = (kappa_sea_salt .* eps_ss) + ...
                                     (kappa_dust .* eps_dust);    
            coarse_mode_kappa = kappa_SeaSalt_Dust_mix; 


            % setting up inputs
            mode1_param = [Pier_ss_N_cloud_get_30min(min30_idx) * 1e6, ...
                           Pier_ss_diam_cloud_get_30min(min30_idx) * 1e-6, ...
                           Pier_ss_gsd_cloud_get_30min(min30_idx), ...
                           coarse_mode_kappa]; 
            mode2_param = [Pier_acc_N_cloud_get_30min(min30_idx) * 1e6, ...
                           Pier_acc_diam_cloud_get_30min(min30_idx) * 1e-6, ...
                           Pier_acc_gsd_cloud_get_30min(min30_idx), ...
                           Pier_kappa_cloud_get_30min(min30_idx)];
            mode3_param = [Pier_ait_N_cloud_get_30min(min30_idx) * 1e6, ...
                           Pier_ait_diam_cloud_get_30min(min30_idx) * 1e-6, ...
                           Pier_ait_gsd_cloud_get_30min(min30_idx), ...
                           Pier_kappa_cloud_get_30min(min30_idx)]; % assumes same kappa as acc mode
            updraft_DL          = DL_pier_cbw50_cloud_get_30min(min30_idx);
            updraft_sigma_w_DL  = DL_pier_sigma_w_cloud_get_30min(min30_idx); % standard deviation of sub-cloud updrafts
            updraft_wstar_DL    = DL_pier_wstar_cloud_get_30min(min30_idx); % characteristic velocity (Fountoukis et al., 2007)
            updraft_KAZR        = interp1(ARSCL_KAZR_z, ...
                                  KAZR_Vd_cloud_get_30min(:,min30_idx),...
                                  DL_pier_cbh_cloud_get_30min(min30_idx)); % interpolate to cloud base
            T_cloud             = interp1(interpsonde_height, ...
                                  interpsonde_temp_cloud_get_30min(:,min30_idx), ...
                                  DL_pier_cbh_cloud_get_30min(min30_idx)); % interpolate to cloud base
            P_cloud             = interp1(interpsonde_height, ...
                                  interpsonde_pres_cloud_get_30min(:,min30_idx), ...
                                  DL_pier_cbh_cloud_get_30min(min30_idx)); % interpolate to cloud base
            cloud_thermo        = [T_cloud+273.15, P_cloud*100];

    
            % check if any data point missing
            ARG00_DL_missing_data       = sum([sum(isnan(mode2_param)),...
                                          isnan(updraft_DL),...
                                          sum(isnan(cloud_thermo))]);
            ARG00_sigma_w_missing_data  = sum([sum(isnan(mode2_param)),...
                                          isnan(updraft_sigma_w_DL),...
                                          sum(isnan(cloud_thermo))]);
            ARG00_wstar_missing_data    = sum([sum(isnan(mode2_param)),...
                                          isnan(updraft_wstar_DL),...
                                          sum(isnan(cloud_thermo))]);  
            ARG00_KAZR_missing_data     = sum([sum(isnan(mode2_param)),...
                                          isnan(updraft_KAZR),...
                                          sum(isnan(cloud_thermo))]);
                            

            %%%%%%%%%%%%%%%% DL %%%%%%%%%%%%%%%%%%%%%%%%
            if ARG00_DL_missing_data > 0 % data missing
    
                smax_ARG00_DL_r             = NaN;
                smax_ARG00_AitAcc_DL_r      = NaN;
                Nd_ARG00_DL_r               = NaN;
                Nd_ARG00_AitAcc_DL_r        = NaN;
                Dact_ARG00_DL_r             = NaN(1,3);
                Dact_ARG00_AitAcc_DL_r      = NaN(1,3);
                smax_ARG00_DL_flag_r        = 1.000;
                smax_ARG00_AitAcc_DL_flag_r = 1.000;
    
            elseif updraft_DL < 0 % negative updraft (cannot solve)
    
                smax_ARG00_DL_r             = NaN;
                smax_ARG00_AitAcc_DL_r      = NaN;
                Nd_ARG00_DL_r               = NaN;
                Nd_ARG00_AitAcc_DL_r        = NaN;
                Dact_ARG00_DL_r             = NaN(1,3);
                Dact_ARG00_AitAcc_DL_r      = NaN(1,3);
                smax_ARG00_DL_flag_r        = 2.000;
                smax_ARG00_AitAcc_DL_flag_r = 2.000;
    
             elseif updraft_DL == 0 % zero updraft (cannot solve)
    
                smax_ARG00_DL_r             = NaN;
                smax_ARG00_AitAcc_DL_r      = NaN;
                Nd_ARG00_DL_r               = NaN;
                Nd_ARG00_AitAcc_DL_r        = NaN;
                Dact_ARG00_DL_r             = NaN(1,3);
                Dact_ARG00_AitAcc_DL_r      = NaN(1,3);
                smax_ARG00_DL_flag_r        = 3.000;
                smax_ARG00_AitAcc_DL_flag_r = 3.000;  
    
            else
                % solve for supersaturation
                [smax_ARG00_DL_r, ...
                 Dact_ARG00_DL_r, ...
                 Nact_ARG00_DL_r] = ParcelActivation_ARG2000_v3(mode1_param, ...
                                                              mode2_param, ...
                                                              mode3_param, ...
                                                              updraft_DL, ...
                                                              cloud_thermo);
                [smax_ARG00_AitAcc_DL_r, ...
                 Dact_ARG00_AitAcc_DL_r, ...
                 Nact_ARG00_AitAcc_DL_r] = ParcelActivation_ARG2000_v3([NaN NaN NaN NaN], ...
                                                                      mode2_param, ...
                                                                      mode3_param, ...
                                                                      updraft_DL, ...
                                                                      cloud_thermo);

                Nd_ARG00_DL_r        = nansum(Nact_ARG00_DL_r);
                Nd_ARG00_AitAcc_DL_r = nansum(Nact_ARG00_AitAcc_DL_r);

                smax_ARG00_DL_flag_r        = 0.000;
                smax_ARG00_AitAcc_DL_flag_r = 0.000;
    
            end % IF: check data 

 
            %%%%%%%%%%%%%%%% sigma_w from DL %%%%%%%%%%%%%%%%%%%%%%%%
            if ARG00_sigma_w_missing_data > 0 % data missing
    
                smax_ARG00_sigma_w_r             = NaN;
                smax_ARG00_AitAcc_sigma_w_r      = NaN;
                Nd_ARG00_sigma_w_r               = NaN;
                Nd_ARG00_AitAcc_sigma_w_r        = NaN;
                Dact_ARG00_sigma_w_r             = NaN(1,3);
                Dact_ARG00_AitAcc_sigma_w_r      = NaN(1,3);
                smax_ARG00_sigma_w_flag_r        = 1.000;
                smax_ARG00_AitAcc_sigma_w_flag_r = 1.000;
    
            elseif updraft_sigma_w_DL < 0 % negative updraft (cannot solve)
    
                smax_ARG00_sigma_w_r             = NaN;
                smax_ARG00_AitAcc_sigma_w_r      = NaN;
                Nd_ARG00_sigma_w_r               = NaN;
                Nd_ARG00_AitAcc_sigma_w_r        = NaN;
                Dact_ARG00_sigma_w_r             = NaN(1,3);
                Dact_ARG00_AitAcc_sigma_w_r      = NaN(1,3);
                smax_ARG00_sigma_w_flag_r        = 2.000;
                smax_ARG00_AitAcc_sigma_w_flag_r = 2.000;
    
             elseif updraft_sigma_w_DL == 0 % zero updraft (cannot solve)
    
                smax_ARG00_sigma_w_r             = NaN;
                smax_ARG00_AitAcc_sigma_w_r      = NaN;
                Nd_ARG00_sigma_w_r               = NaN;
                Nd_ARG00_AitAcc_sigma_w_r        = NaN;
                Dact_ARG00_sigma_w_r             = NaN(1,3);
                Dact_ARG00_AitAcc_sigma_w_r      = NaN(1,3);
                smax_ARG00_sigma_w_flag_r        = 3.000;
                smax_ARG00_AitAcc_sigma_w_flag_r = 3.000;  
    
            else
                % solve for supersaturation
                [smax_ARG00_sigma_w_r, ...
                 Dact_ARG00_sigma_w_r, ...
                 Nact_ARG00_sigma_w_r] = ParcelActivation_ARG2000_v3(mode1_param, ...
                                                                   mode2_param, ...
                                                                   mode3_param, ...
                                                                   updraft_sigma_w_DL, ...
                                                                   cloud_thermo);
                [smax_ARG00_AitAcc_sigma_w_r, ...
                 Dact_ARG00_AitAcc_sigma_w_r, ...
                 Nact_ARG00_AitAcc_sigma_w_r] = ParcelActivation_ARG2000_v3([NaN NaN NaN NaN], ...
                                                                          mode2_param, ...
                                                                          mode3_param, ...
                                                                          updraft_sigma_w_DL, ...
                                                                          cloud_thermo);
                Nd_ARG00_sigma_w_r        = nansum(Nact_ARG00_sigma_w_r);
                Nd_ARG00_AitAcc_sigma_w_r = nansum(Nact_ARG00_AitAcc_sigma_w_r);

                smax_ARG00_sigma_w_flag_r        = 0.000;
                smax_ARG00_AitAcc_sigma_w_flag_r = 0.000;
    
            end % IF: check data 


            %%%%%%%%%%%%%%%% wstar from DL %%%%%%%%%%%%%%%%%%%%%%%%
            if ARG00_wstar_missing_data > 0 % data missing
    
                smax_ARG00_wstar_r             = NaN;
                smax_ARG00_AitAcc_wstar_r      = NaN;
                Nd_ARG00_wstar_r               = NaN;
                Nd_ARG00_AitAcc_wstar_r        = NaN;
                Dact_ARG00_wstar_r             = NaN(1,3);
                Dact_ARG00_AitAcc_wstar_r      = NaN(1,3);
                smax_ARG00_wstar_flag_r        = 1.000;
                smax_ARG00_AitAcc_wstar_flag_r = 1.000;
    
            elseif updraft_wstar_DL < 0 % negative updraft (cannot solve)
    
                smax_ARG00_wstar_r             = NaN;
                smax_ARG00_AitAcc_wstar_r      = NaN;
                Nd_ARG00_wstar_r               = NaN;
                Nd_ARG00_AitAcc_wstar_r        = NaN;
                Dact_ARG00_wstar_r             = NaN(1,3);
                Dact_ARG00_AitAcc_wstar_r      = NaN(1,3);
                smax_ARG00_wstar_flag_r        = 2.000;
                smax_ARG00_AitAcc_wstar_flag_r = 2.000;
    
             elseif updraft_wstar_DL == 0 % zero updraft (cannot solve)
    
                smax_ARG00_wstar_r             = NaN;
                smax_ARG00_AitAcc_wstar_r      = NaN;
                Nd_ARG00_wstar_r               = NaN;
                Nd_ARG00_AitAcc_wstar_r        = NaN;
                Dact_ARG00_wstar_r             = NaN(1,3);
                Dact_ARG00_AitAcc_wstar_r      = NaN(1,3);
                smax_ARG00_wstar_flag_r        = 3.000;
                smax_ARG00_AitAcc_wstar_flag_r = 3.000;  
    
            else
                % solve for supersaturation
                [smax_ARG00_wstar_r, ...
                 Dact_ARG00_wstar_r, ...
                 Nact_ARG00_wstar_r] = ParcelActivation_ARG2000_v3(mode1_param, ...
                                                                 mode2_param, ...
                                                                 mode3_param, ...
                                                                 updraft_wstar_DL, ...
                                                                 cloud_thermo);
                [smax_ARG00_AitAcc_wstar_r, ...
                 Dact_ARG00_AitAcc_wstar_r, ...
                 Nact_ARG00_AitAcc_wstar_r] = ParcelActivation_ARG2000_v3([NaN NaN NaN NaN], ...
                                                                        mode2_param, ...
                                                                        mode3_param, ...
                                                                        updraft_wstar_DL, ...
                                                                        cloud_thermo);

                Nd_ARG00_wstar_r        = nansum(Nact_ARG00_wstar_r);
                Nd_ARG00_AitAcc_wstar_r = nansum(Nact_ARG00_AitAcc_wstar_r);

                smax_ARG00_wstar_flag_r        = 0.000;
                smax_ARG00_AitAcc_wstar_flag_r = 0.000;
    
            end % IF: check data 


    
            %%%%%%%%%%%%%%%% KAZR %%%%%%%%%%%%%%%%%%%%%%%%
            if ARG00_KAZR_missing_data > 0 % data missing
    
                smax_ARG00_KAZR_r             = NaN;
                smax_ARG00_AitAcc_KAZR_r      = NaN;
                smax_ARG00_KAZR_flag_r        = 1.000;
                smax_ARG00_AitAcc_KAZR_flag_r = 1.000;
    
            elseif updraft_KAZR < 0 % negative updraft (cannot solve)
    
                smax_ARG00_KAZR_r             = NaN;
                smax_ARG00_AitAcc_KAZR_r      = NaN;        
                smax_ARG00_KAZR_flag_r        = 2.000;
                smax_ARG00_AitAcc_KAZR_flag_r = 2.000;
    
            elseif updraft_KAZR == 0 % zero updraft (cannot solve)
    
                smax_ARG00_KAZR_r             = NaN;
                smax_ARG00_AitAcc_KAZR_r      = NaN;        
                smax_ARG00_KAZR_flag_r        = 2.000;
                smax_ARG00_AitAcc_KAZR_flag_r = 2.000;
    
            else
                % solve for supersaturation
                smax_ARG00_KAZR_r = ParcelActivation_ARG2000_v3(mode1_param, ...
                                                                mode2_param, ...
                                                                mode3_param, ...
                                                                updraft_KAZR, ...
                                                                cloud_thermo);
    
                smax_ARG00_AitAcc_KAZR_r = ParcelActivation_ARG2000_v3([NaN NaN NaN NaN], ...
                                                                       mode2_param, ...
                                                                       mode3_param, ...
                                                                       updraft_KAZR, ...
                                                                       cloud_thermo);
    
                smax_ARG00_KAZR_flag_r        = 0.000;
                smax_ARG00_AitAcc_KAZR_flag_r = 0.000;
    
            end % IF: check data 


       % save data
       smax_ARG00_DL_SoledadCloud_30min               = [smax_ARG00_DL_SoledadCloud_30min smax_ARG00_DL_r];
       smax_ARG00_AitAcc_DL_SoledadCloud_30min        = [smax_ARG00_AitAcc_DL_SoledadCloud_30min smax_ARG00_AitAcc_DL_r];
       smax_ARG00_DL_flag_SoledadCloud_30min          = [smax_ARG00_DL_flag_SoledadCloud_30min smax_ARG00_DL_flag_r];
       smax_ARG00_AitAcc_DL_flag_SoledadCloud_30min   = [smax_ARG00_AitAcc_DL_flag_SoledadCloud_30min smax_ARG00_AitAcc_DL_flag_r];
       Nd_ARG00_DL_SoledadCloud_30min                 = [Nd_ARG00_DL_SoledadCloud_30min Nd_ARG00_DL_r];
       Nd_ARG00_AitAcc_DL_SoledadCloud_30min          = [Nd_ARG00_AitAcc_DL_SoledadCloud_30min Nd_ARG00_AitAcc_DL_r];      
       Dact_ARG00_DL_SoledadCloud_30min               = [Dact_ARG00_DL_SoledadCloud_30min Dact_ARG00_DL_r'];
       Dact_ARG00_AitAcc_DL_SoledadCloud_30min        = [Dact_ARG00_AitAcc_DL_SoledadCloud_30min Dact_ARG00_AitAcc_DL_r'];
           

       smax_ARG00_KAZR_SoledadCloud_30min             = [smax_ARG00_KAZR_SoledadCloud_30min smax_ARG00_KAZR_r];
       smax_ARG00_AitAcc_KAZR_SoledadCloud_30min      = [smax_ARG00_AitAcc_KAZR_SoledadCloud_30min smax_ARG00_AitAcc_KAZR_r];
       smax_ARG00_KAZR_flag_SoledadCloud_30min        = [smax_ARG00_KAZR_flag_SoledadCloud_30min smax_ARG00_KAZR_flag_r];
       smax_ARG00_AitAcc_KAZR_flag_SoledadCloud_30min = [smax_ARG00_AitAcc_KAZR_flag_SoledadCloud_30min smax_ARG00_AitAcc_KAZR_flag_r];
      

       smax_ARG00_sigma_w_SoledadCloud_30min               = [smax_ARG00_sigma_w_SoledadCloud_30min smax_ARG00_sigma_w_r];
       smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min        = [smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min smax_ARG00_AitAcc_sigma_w_r];
       smax_ARG00_sigma_w_flag_SoledadCloud_30min          = [smax_ARG00_sigma_w_flag_SoledadCloud_30min smax_ARG00_sigma_w_flag_r];
       smax_ARG00_AitAcc_sigma_w_flag_SoledadCloud_30min   = [smax_ARG00_AitAcc_sigma_w_flag_SoledadCloud_30min smax_ARG00_AitAcc_sigma_w_flag_r];
       Nd_ARG00_sigma_w_SoledadCloud_30min                 = [Nd_ARG00_sigma_w_SoledadCloud_30min Nd_ARG00_sigma_w_r];
       Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min          = [Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min Nd_ARG00_AitAcc_sigma_w_r];
       Dact_ARG00_sigma_w_SoledadCloud_30min               = [Dact_ARG00_sigma_w_SoledadCloud_30min Dact_ARG00_sigma_w_r'];
       Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min        = [Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min Dact_ARG00_AitAcc_sigma_w_r'];
          
       smax_ARG00_wstar_SoledadCloud_30min               = [smax_ARG00_wstar_SoledadCloud_30min smax_ARG00_wstar_r];
       smax_ARG00_AitAcc_wstar_SoledadCloud_30min        = [smax_ARG00_AitAcc_wstar_SoledadCloud_30min smax_ARG00_AitAcc_wstar_r];
       smax_ARG00_wstar_flag_SoledadCloud_30min          = [smax_ARG00_wstar_flag_SoledadCloud_30min smax_ARG00_wstar_flag_r];
       smax_ARG00_AitAcc_wstar_flag_SoledadCloud_30min   = [smax_ARG00_AitAcc_wstar_flag_SoledadCloud_30min smax_ARG00_AitAcc_wstar_flag_r];
       Nd_ARG00_wstar_SoledadCloud_30min                 = [Nd_ARG00_wstar_SoledadCloud_30min Nd_ARG00_wstar_r];
       Nd_ARG00_AitAcc_wstar_SoledadCloud_30min          = [Nd_ARG00_AitAcc_wstar_SoledadCloud_30min Nd_ARG00_AitAcc_wstar_r];
       Dact_ARG00_wstar_SoledadCloud_30min               = [Dact_ARG00_wstar_SoledadCloud_30min Dact_ARG00_wstar_r'];
       Dact_ARG00_AitAcc_wstar_SoledadCloud_30min        = [Dact_ARG00_AitAcc_wstar_SoledadCloud_30min Dact_ARG00_AitAcc_wstar_r'];
        

        end % FOR: Loop through 30-min data

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    end % IF: checking if cloud times found in the data

end % FOR: looping through cloud events



%% Flag and Filter Data
close all; clc


% all flag values
flag_ID = [0.000;
           0.001;
           0.002;
           0.100;
           0.101;
           0.102;
           0.110;
           0.111;
           0.112;
           0.200;
           0.201;
           0.202;
           0.210;
           0.211;
           0.212;
           1.000;
           1.100;
           1.110;
           1.200;
           1.210;
           2.000; 
           3.000;
           3.001;
           3.002;
           3.100;
           3.101;
           3.102;
           3.110;
           3.111;
           3.112;
           3.200;
           3.201;
           3.202;
           3.210;
           3.211;
           3.212;
           4.000;
           4.001;
           4.002;
           4.100;
           4.101;
           4.102;
           4.110;
           4.111;
           4.112;
           4.200;
           4.201;
           4.202;
           4.210;
           4.211;
           4.212;
           100.000;
           2.001;
           2.002;
           8.000];

% "ok" flags
ok_flags = [flag_ID(1);
            flag_ID(7);
            flag_ID(13);
            flag_ID(22);
            flag_ID(28);
            flag_ID(34);
            flag_ID(37);
            flag_ID(43);
            flag_ID(49)]; 

% potentially ok: 15, 24, 30, 36, 39, 45, 51


% empty vectors to fill flag counts
Pier_seff_CCN_NDROP_LowCloud_flag_count_1hr                     = NaN(length(flag_ID), 1);
Pier_seff_NHM_CCN_LowCloud_flag_count_1hr                       = NaN(length(flag_ID), 1);                    
Pier_seff_DHM_kappa_LowCloud_flag_count_30min                   = NaN(length(flag_ID), 1);
Pier_seff_Wang25_LowCloud_flag_count_30min                      = NaN(length(flag_ID), 1);
Pier_smax_ARG00_DL_LowCloud_flag_count_30min                    = NaN(length(flag_ID), 1);                  
Pier_smax_ARG00_AitAcc_DL_LowCloud_flag_count_30min             = NaN(length(flag_ID), 1);         
Pier_smax_ARG00_KAZR_LowCloud_flag_count_30min                  = NaN(length(flag_ID), 1);                  
Pier_smax_ARG00_AitAcc_KAZR_LowCloud_flag_count_30min           = NaN(length(flag_ID), 1);       
Pier_seff_CCN_NDROP_SoledadCloud_flag_count_1hr                 = NaN(length(flag_ID), 1);                                
Pier_seff_NHM_CCN_SoledadCloud_flag_count_1hr                   = NaN(length(flag_ID), 1);                  
Pier_seff_DHM_kappa_SoledadCloud_flag_count_30min               = NaN(length(flag_ID), 1);                         
Pier_seff_Wang25_SoledadCloud_flag_count_30min                  = NaN(length(flag_ID), 1);                               
Pier_smax_ARG00_DL_SoledadCloud_flag_count_30min                = NaN(length(flag_ID), 1);                
Pier_smax_ARG00_AitAcc_DL_SoledadCloud_flag_count_30min         = NaN(length(flag_ID), 1);              
Pier_smax_ARG00_KAZR_SoledadCloud_flag_count_30min              = NaN(length(flag_ID), 1);              
Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_flag_count_30min       = NaN(length(flag_ID), 1);        
Pier_seff_PSD_Nd_kappa_SoledadPreCloud_flag_count_5min          = NaN(length(flag_ID), 1);          
Pier_seff_CCN_NDROP_SoledadPreCloud_flag_count_5min             = NaN(length(flag_ID), 1);  
Pier_seff_CCN_FM120_SoledadCloud_flag_count_1hr                 = NaN(length(flag_ID), 1);
Pier_smax_ARG00_sigma_w_flag_LowCloud_count_30min               = NaN(length(flag_ID), 1);
Pier_smax_ARG00_AitAcc_sigma_w_flag_LowCloud_count_30min        = NaN(length(flag_ID), 1);   
Pier_smax_ARG00_wstar_flag_LowCloud_count_30min                 = NaN(length(flag_ID), 1);
Pier_smax_ARG00_AitAcc_wstar_flag_LowCloud_count_30min          = NaN(length(flag_ID), 1);
Pier_smax_ARG00_sigma_w_flag_SoledadCloud_count_30min           = NaN(length(flag_ID), 1);
Pier_smax_ARG00_AitAcc_sigma_w_flag_SoledadCloud_count_30min    = NaN(length(flag_ID), 1);
Pier_smax_ARG00_wstar_flag_SoledadCloud_count_30min             = NaN(length(flag_ID), 1);
Pier_smax_ARG00_AitAcc_wstar_flag_SoledadCloud_count_30min      = NaN(length(flag_ID), 1);

% count flags
for i = 1:length(flag_ID)

    Pier_seff_CCN_NDROP_LowCloud_flag_count_1hr(i,1)                    = length(find(seff_CCN_NDROP_flag_LowCloud_1hr == flag_ID(i)));
    Pier_seff_NHM_CCN_LowCloud_flag_count_1hr(i,1)                      = length(find(seff_NHM_CCN_flag_LowCloud_1hr == flag_ID(i)));               
    Pier_seff_DHM_kappa_LowCloud_flag_count_30min(i,1)                  = length(find(seff_DHM_kappa_flag_LowCloud_30min == flag_ID(i)));
    Pier_seff_Wang25_LowCloud_flag_count_30min(i,1)                     = length(find(seff_Wang25_flag_LowCloud_30min == flag_ID(i)));
    Pier_smax_ARG00_DL_LowCloud_flag_count_30min(i,1)                   = length(find(smax_ARG00_DL_flag_LowCloud_30min == flag_ID(i)));                 
    Pier_smax_ARG00_AitAcc_DL_LowCloud_flag_count_30min(i,1)            = length(find(smax_ARG00_AitAcc_DL_flag_LowCloud_30min == flag_ID(i)));        
    Pier_smax_ARG00_KAZR_LowCloud_flag_count_30min(i,1)                 = length(find(smax_ARG00_KAZR_flag_LowCloud_30min == flag_ID(i)));                  
    Pier_smax_ARG00_AitAcc_KAZR_LowCloud_flag_count_30min(i,1)          = length(find(smax_ARG00_AitAcc_KAZR_flag_LowCloud_30min == flag_ID(i)));       
    Pier_seff_CCN_NDROP_SoledadCloud_flag_count_1hr(i,1)                = length(find(seff_CCN_NDROP_flag_SoledadCloud_1hr == flag_ID(i)));                               
    Pier_seff_NHM_CCN_SoledadCloud_flag_count_1hr(i,1)                  = length(find(seff_NHM_CCN_flag_SoledadCloud_1hr == flag_ID(i)));                  
    Pier_seff_DHM_kappa_SoledadCloud_flag_count_30min(i,1)              = length(find(seff_DHM_kappa_flag_SoledadCloud_30min == flag_ID(i)));                       
    Pier_seff_Wang25_SoledadCloud_flag_count_30min(i,1)                 = length(find(seff_Wang25_flag_SoledadCloud_30min == flag_ID(i)));                              
    Pier_smax_ARG00_DL_SoledadCloud_flag_count_30min(i,1)               = length(find(smax_ARG00_DL_flag_SoledadCloud_30min == flag_ID(i)));               
    Pier_smax_ARG00_AitAcc_DL_SoledadCloud_flag_count_30min(i,1)        = length(find(smax_ARG00_AitAcc_DL_flag_SoledadCloud_30min == flag_ID(i)));             
    Pier_smax_ARG00_KAZR_SoledadCloud_flag_count_30min(i,1)             = length(find(smax_ARG00_KAZR_flag_SoledadCloud_30min == flag_ID(i)));             
    Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_flag_count_30min(i,1)      = length(find(smax_ARG00_AitAcc_KAZR_flag_SoledadCloud_30min == flag_ID(i)));       
    Pier_seff_PSD_Nd_kappa_SoledadPreCloud_flag_count_5min(i,1)         = length(find(seff_PSD_Nd_kappa_flag_SoledadPreCloud_5min == flag_ID(i)));          
    Pier_seff_CCN_NDROP_SoledadPreCloud_flag_count_5min(i,1)            = length(find(seff_CCN_NDROP_flag_SoledadPreCloud_5min == flag_ID(i)));          
    Pier_seff_CCN_FM120_SoledadCloud_flag_count_1hr(i,1)                = length(find(seff_CCN_FM120_flag_SoledadCloud_1hr == flag_ID(i)));   
    Pier_smax_ARG00_sigma_w_flag_LowCloud_count_30min(i,1)              = length(find(smax_ARG00_sigma_w_flag_LowCloud_30min == flag_ID(i)));   
    Pier_smax_ARG00_AitAcc_sigma_w_flag_LowCloud_count_30min(i,1)       = length(find(smax_ARG00_AitAcc_sigma_w_flag_LowCloud_30min == flag_ID(i)));   
    Pier_smax_ARG00_wstar_flag_LowCloud_count_30min(i,1)                = length(find(smax_ARG00_wstar_flag_LowCloud_30min == flag_ID(i)));   
    Pier_smax_ARG00_AitAcc_wstar_flag_LowCloud_count_30min(i,1)         = length(find(smax_ARG00_AitAcc_wstar_flag_LowCloud_30min == flag_ID(i)));   
    Pier_smax_ARG00_sigma_w_flag_SoledadCloud_count_30min(i,1)          = length(find(smax_ARG00_sigma_w_flag_SoledadCloud_30min == flag_ID(i)));   
    Pier_smax_ARG00_AitAcc_sigma_w_flag_SoledadCloud_count_30min(i,1)   = length(find(smax_ARG00_AitAcc_sigma_w_flag_SoledadCloud_30min == flag_ID(i))); 
    Pier_smax_ARG00_wstar_flag_SoledadCloud_count_30min(i,1)            = length(find(smax_ARG00_wstar_flag_SoledadCloud_30min == flag_ID(i))); 
    Pier_smax_ARG00_AitAcc_wstar_flag_SoledadCloud_count_30min(i,1)     = length(find(smax_ARG00_AitAcc_wstar_flag_SoledadCloud_30min == flag_ID(i))); 

end

% empty matrices to fill for filtered data
seff_CCN_NDROP_LowCloud_1hr_filtered                            = NaN(1, length(EPCAPE_time_1hr));
seff_NHM_CCN_LowCloud_1hr_filtered                              = NaN(1, length(EPCAPE_time_1hr));                   
seff_DHM_kappa_LowCloud_30min_filtered                          = NaN(1, length(EPCAPE_time_30min));
seff_Wang25_LowCloud_30min_filtered                             = NaN(1, length(EPCAPE_time_30min));
smax_ARG00_DL_LowCloud_30min_filtered                           = NaN(1, length(EPCAPE_time_30min));                  
smax_ARG00_AitAcc_DL_LowCloud_30min_filtered                    = NaN(1, length(EPCAPE_time_30min));        
smax_ARG00_KAZR_LowCloud_30min_filtered                         = NaN(1, length(EPCAPE_time_30min));                  
smax_ARG00_AitAcc_KAZR_LowCloud_30min_filtered                  = NaN(1, length(EPCAPE_time_30min));    
seff_CCN_NDROP_SoledadCloud_1hr_filtered                        = NaN(1, length(time_SoledadCloud_1hr));                 
seff_NHM_CCN_SoledadCloud_1hr_filtered                          = NaN(1, length(time_SoledadCloud_1hr));                  
seff_DHM_kappa_SoledadCloud_30min_filtered                      = NaN(1, length(time_SoledadCloud_30min));               
seff_Wang25_SoledadCloud_30min_filtered                         = NaN(1, length(time_SoledadCloud_30min));                
smax_ARG00_DL_SoledadCloud_30min_filtered                       = NaN(1, length(time_SoledadCloud_30min));                 
smax_ARG00_AitAcc_DL_SoledadCloud_30min_filtered                = NaN(1, length(time_SoledadCloud_30min));         
smax_ARG00_KAZR_SoledadCloud_30min_filtered                     = NaN(1, length(time_SoledadCloud_30min));            
smax_ARG00_AitAcc_KAZR_SoledadCloud_30min_filtered              = NaN(1, length(time_SoledadCloud_30min));           
seff_PSD_Nd_kappa_SoledadPreCloud_5min_filtered                 = NaN(1, length(time_SoledadCloud_5min));          
seff_CCN_NDROP_SoledadPreCloud_5min_filtered                    = NaN(1, length(time_SoledadCloud_5min)); 
smax_ARG00_sigma_w_SoledadCloud_30min_filtered                  = NaN(1, length(time_SoledadCloud_30min));     
smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min_filtered           = NaN(1, length(time_SoledadCloud_30min));     
smax_ARG00_wstar_SoledadCloud_30min_filtered                    = NaN(1, length(time_SoledadCloud_30min));     
smax_ARG00_AitAcc_wstar_SoledadCloud_30min_filtered             = NaN(1, length(time_SoledadCloud_30min));     
Nd_ARG00_DL_SoledadCloud_30min_filtered                         = NaN(1, length(time_SoledadCloud_30min));     
Nd_ARG00_AitAcc_DL_SoledadCloud_30min_filtered                  = NaN(1, length(time_SoledadCloud_30min));     
Nd_ARG00_sigma_w_SoledadCloud_30min_filtered                    = NaN(1, length(time_SoledadCloud_30min));     
Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min_filtered             = NaN(1, length(time_SoledadCloud_30min));     
Nd_ARG00_wstar_SoledadCloud_30min_filtered                      = NaN(1, length(time_SoledadCloud_30min));     
Nd_ARG00_AitAcc_wstar_SoledadCloud_30min_filtered               = NaN(1, length(time_SoledadCloud_30min));     
Dact_ARG00_DL_SoledadCloud_30min_filtered                       = NaN(1, length(time_SoledadCloud_30min));     
Dact_ARG00_AitAcc_DL_SoledadCloud_30min_filtered                = NaN(1, length(time_SoledadCloud_30min));     
Dact_ARG00_sigma_w_SoledadCloud_30min_filtered                  = NaN(1, length(time_SoledadCloud_30min));     
Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min_filtered           = NaN(1, length(time_SoledadCloud_30min));     
Dact_ARG00_wstar_SoledadCloud_30min_filtered                    = NaN(1, length(time_SoledadCloud_30min));     
Dact_ARG00_AitAcc_wstar_SoledadCloud_30min_filtered             = NaN(1, length(time_SoledadCloud_30min));     
seff_CCN_FM120_SoledadCloud_1hr_filtered                        = NaN(1, length(time_SoledadCloud_1hr));
smax_ARG00_sigma_w_LowCloud_30min_filtered                      = NaN(1, length(EPCAPE_time_30min));
smax_ARG00_AitAcc_sigma_w_LowCloud_30min_filtered               = NaN(1, length(EPCAPE_time_30min));    
smax_ARG00_wstar_LowCloud_30min_filtered                        = NaN(1, length(EPCAPE_time_30min));  
smax_ARG00_AitAcc_wstar_LowCloud_30min_filtered                 = NaN(1, length(EPCAPE_time_30min));     

 

% filter data
for i = 1:length(ok_flags)

    % find where ok flag is met
    seff_CCN_NDROP_LowCloud_1hr_ok               = find(seff_CCN_NDROP_flag_LowCloud_1hr == ok_flags(i));
    seff_NHM_CCN_LowCloud_1hr_ok                 = find(seff_NHM_CCN_flag_LowCloud_1hr == ok_flags(i));               
    seff_DHM_kappa_LowCloud_30min_ok             = find(seff_DHM_kappa_flag_LowCloud_30min == ok_flags(i));
    seff_Wang25_LowCloud_30min_ok                = find(seff_Wang25_flag_LowCloud_30min == ok_flags(i));
    smax_ARG00_DL_LowCloud_30min_ok              = find(smax_ARG00_DL_flag_LowCloud_30min == ok_flags(i));                  
    smax_ARG00_AitAcc_DL_LowCloud_30min_ok       = find(smax_ARG00_AitAcc_DL_flag_LowCloud_30min == ok_flags(i));        
    smax_ARG00_KAZR_LowCloud_30min_ok            = find(smax_ARG00_KAZR_flag_LowCloud_30min == ok_flags(i));                 
    smax_ARG00_AitAcc_KAZR_LowCloud_30min_ok     = find(smax_ARG00_AitAcc_KAZR_flag_LowCloud_30min == ok_flags(i));    
    seff_CCN_NDROP_SoledadCloud_1hr_ok           = find(seff_CCN_NDROP_flag_SoledadCloud_1hr == ok_flags(i));                 
    seff_NHM_CCN_SoledadCloud_1hr_ok             = find(seff_NHM_CCN_flag_SoledadCloud_1hr == ok_flags(i));                
    seff_DHM_kappa_SoledadCloud_30min_ok         = find(seff_DHM_kappa_flag_SoledadCloud_30min == ok_flags(i));              
    seff_Wang25_SoledadCloud_30min_ok            = find(seff_Wang25_flag_SoledadCloud_30min == ok_flags(i));            
    smax_ARG00_DL_SoledadCloud_30min_ok          = find(smax_ARG00_DL_flag_SoledadCloud_30min == ok_flags(i));                
    smax_ARG00_AitAcc_DL_SoledadCloud_30min_ok   = find(smax_ARG00_AitAcc_DL_flag_SoledadCloud_30min == ok_flags(i));       
    smax_ARG00_KAZR_SoledadCloud_30min_ok        = find(smax_ARG00_KAZR_flag_SoledadCloud_30min == ok_flags(i));           
    smax_ARG00_AitAcc_KAZR_SoledadCloud_30min_ok = find(smax_ARG00_AitAcc_KAZR_flag_SoledadCloud_30min == ok_flags(i));         
    seff_PSD_Nd_kappa_SoledadPreCloud_5min_ok    = find(seff_PSD_Nd_kappa_flag_SoledadPreCloud_5min == ok_flags(i));         
    seff_CCN_NDROP_SoledadPreCloud_5min_ok       = find(seff_CCN_NDROP_flag_SoledadPreCloud_5min == ok_flags(i));
    smax_ARG00_sigma_w_SoledadCloud_30min_ok         = find(smax_ARG00_sigma_w_flag_SoledadCloud_30min == ok_flags(i));
    smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min_ok  = find(smax_ARG00_AitAcc_sigma_w_flag_SoledadCloud_30min == ok_flags(i));  
    smax_ARG00_wstar_SoledadCloud_30min_ok           = find(smax_ARG00_wstar_flag_SoledadCloud_30min == ok_flags(i));    
    smax_ARG00_AitAcc_wstar_SoledadCloud_30min_ok    = find(smax_ARG00_AitAcc_wstar_flag_SoledadCloud_30min == ok_flags(i));
    seff_CCN_FM120_SoledadCloud_1hr_ok               = find(seff_CCN_FM120_flag_SoledadCloud_1hr == ok_flags(i));
    smax_ARG00_sigma_w_LowCloud_30min_ok          = find(smax_ARG00_sigma_w_flag_LowCloud_30min == ok_flags(i));
    smax_ARG00_AitAcc_sigma_w_LowCloud_30min_ok   = find(smax_ARG00_AitAcc_sigma_w_flag_LowCloud_30min == ok_flags(i));   
    smax_ARG00_wstar_LowCloud_30min_ok            = find(smax_ARG00_wstar_flag_LowCloud_30min == ok_flags(i));  
    smax_ARG00_AitAcc_wstar_LowCloud_30min_ok     = find(smax_ARG00_AitAcc_wstar_flag_LowCloud_30min == ok_flags(i));    


    % fill with ok retrievals
    seff_CCN_NDROP_LowCloud_1hr_filtered(:,seff_CCN_NDROP_LowCloud_1hr_ok)                                      = seff_CCN_NDROP_LowCloud_1hr(seff_CCN_NDROP_LowCloud_1hr_ok);
    seff_NHM_CCN_LowCloud_1hr_filtered(:,seff_NHM_CCN_LowCloud_1hr_ok)                                          = seff_NHM_CCN_LowCloud_1hr(seff_NHM_CCN_LowCloud_1hr_ok);              
    seff_DHM_kappa_LowCloud_30min_filtered(:,seff_DHM_kappa_LowCloud_30min_ok)                                  = seff_DHM_kappa_LowCloud_30min(seff_DHM_kappa_LowCloud_30min_ok);
    seff_Wang25_LowCloud_30min_filtered(:,seff_Wang25_LowCloud_30min_ok)                                        = seff_Wang25_LowCloud_30min(seff_Wang25_LowCloud_30min_ok);
    smax_ARG00_DL_LowCloud_30min_filtered(:,smax_ARG00_DL_LowCloud_30min_ok)                                    = smax_ARG00_DL_LowCloud_30min(smax_ARG00_DL_LowCloud_30min_ok);                 
    smax_ARG00_AitAcc_DL_LowCloud_30min_filtered(:,smax_ARG00_AitAcc_DL_LowCloud_30min_ok)                      = smax_ARG00_AitAcc_DL_LowCloud_30min(smax_ARG00_AitAcc_DL_LowCloud_30min_ok);        
    smax_ARG00_KAZR_LowCloud_30min_filtered(:,smax_ARG00_KAZR_LowCloud_30min_ok)                                = smax_ARG00_KAZR_LowCloud_30min(smax_ARG00_KAZR_LowCloud_30min_ok);                
    smax_ARG00_AitAcc_KAZR_LowCloud_30min_filtered(:,smax_ARG00_AitAcc_KAZR_LowCloud_30min_ok)                  = smax_ARG00_AitAcc_KAZR_LowCloud_30min(smax_ARG00_AitAcc_KAZR_LowCloud_30min_ok);    
    seff_CCN_NDROP_SoledadCloud_1hr_filtered(:,seff_CCN_NDROP_SoledadCloud_1hr_ok)                              = seff_CCN_NDROP_SoledadCloud_1hr(seff_CCN_NDROP_SoledadCloud_1hr_ok);            
    seff_NHM_CCN_SoledadCloud_1hr_filtered(:,seff_NHM_CCN_SoledadCloud_1hr_ok)                                  = seff_NHM_CCN_SoledadCloud_1hr(seff_NHM_CCN_SoledadCloud_1hr_ok);                
    seff_DHM_kappa_SoledadCloud_30min_filtered(:,seff_DHM_kappa_SoledadCloud_30min_ok)                          = seff_DHM_kappa_SoledadCloud_30min(seff_DHM_kappa_SoledadCloud_30min_ok);              
    seff_Wang25_SoledadCloud_30min_filtered(:,seff_Wang25_SoledadCloud_30min_ok)                                = seff_Wang25_SoledadCloud_30min(seff_Wang25_SoledadCloud_30min_ok);               
    smax_ARG00_DL_SoledadCloud_30min_filtered(:,smax_ARG00_DL_SoledadCloud_30min_ok)                            = smax_ARG00_DL_SoledadCloud_30min(smax_ARG00_DL_SoledadCloud_30min_ok);               
    Nd_ARG00_DL_SoledadCloud_30min_filtered(:,smax_ARG00_DL_SoledadCloud_30min_ok)                              = Nd_ARG00_DL_SoledadCloud_30min(smax_ARG00_DL_SoledadCloud_30min_ok);               
    Dact_ARG00_DL_SoledadCloud_30min_filtered(:,smax_ARG00_DL_SoledadCloud_30min_ok)                            = Dact_ARG00_DL_SoledadCloud_30min(smax_ARG00_DL_SoledadCloud_30min_ok);                  
    smax_ARG00_AitAcc_DL_SoledadCloud_30min_filtered(:,smax_ARG00_AitAcc_DL_SoledadCloud_30min_ok)              = smax_ARG00_AitAcc_DL_SoledadCloud_30min(smax_ARG00_AitAcc_DL_SoledadCloud_30min_ok);        
    Nd_ARG00_AitAcc_DL_SoledadCloud_30min_filtered(:,smax_ARG00_AitAcc_DL_SoledadCloud_30min_ok)                = Nd_ARG00_AitAcc_DL_SoledadCloud_30min(smax_ARG00_AitAcc_DL_SoledadCloud_30min_ok);    
    Dact_ARG00_AitAcc_DL_SoledadCloud_30min_filtered(:,smax_ARG00_AitAcc_DL_SoledadCloud_30min_ok)              = Dact_ARG00_AitAcc_DL_SoledadCloud_30min(smax_ARG00_AitAcc_DL_SoledadCloud_30min_ok);        
    smax_ARG00_KAZR_SoledadCloud_30min_filtered(:,smax_ARG00_KAZR_SoledadCloud_30min_ok)                        = smax_ARG00_KAZR_SoledadCloud_30min(smax_ARG00_KAZR_SoledadCloud_30min_ok);      
    smax_ARG00_AitAcc_KAZR_SoledadCloud_30min_filtered(:,smax_ARG00_AitAcc_KAZR_SoledadCloud_30min_ok)          = smax_ARG00_AitAcc_KAZR_SoledadCloud_30min(smax_ARG00_AitAcc_KAZR_SoledadCloud_30min_ok);         
    seff_PSD_Nd_kappa_SoledadPreCloud_5min_filtered(:,seff_PSD_Nd_kappa_SoledadPreCloud_5min_ok)                = seff_PSD_Nd_kappa_SoledadPreCloud_5min(seff_PSD_Nd_kappa_SoledadPreCloud_5min_ok);         
    seff_CCN_NDROP_SoledadPreCloud_5min_filtered(:,seff_CCN_NDROP_SoledadPreCloud_5min_ok)                      = seff_CCN_NDROP_SoledadPreCloud_5min(seff_CCN_NDROP_SoledadPreCloud_5min_ok);
    smax_ARG00_sigma_w_SoledadCloud_30min_filtered(:,smax_ARG00_sigma_w_SoledadCloud_30min_ok)                  = smax_ARG00_sigma_w_SoledadCloud_30min(smax_ARG00_sigma_w_SoledadCloud_30min_ok);     
    Nd_ARG00_sigma_w_SoledadCloud_30min_filtered(:,smax_ARG00_sigma_w_SoledadCloud_30min_ok)                    = Nd_ARG00_sigma_w_SoledadCloud_30min(smax_ARG00_sigma_w_SoledadCloud_30min_ok);     
    Dact_ARG00_sigma_w_SoledadCloud_30min_filtered(:,smax_ARG00_sigma_w_SoledadCloud_30min_ok)                  = Dact_ARG00_sigma_w_SoledadCloud_30min(smax_ARG00_sigma_w_SoledadCloud_30min_ok);     
    smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min_filtered(:,smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min_ok)    = smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min(smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min_ok);     
    Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min_filtered(:,smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min_ok)      = Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min(smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min_ok);     
    Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min_filtered(:,smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min_ok)    = Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min(smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min_ok);     
    smax_ARG00_wstar_SoledadCloud_30min_filtered(:,smax_ARG00_wstar_SoledadCloud_30min_ok)                      = smax_ARG00_wstar_SoledadCloud_30min(smax_ARG00_wstar_SoledadCloud_30min_ok);     
    Nd_ARG00_wstar_SoledadCloud_30min_filtered(:,smax_ARG00_wstar_SoledadCloud_30min_ok)                        = Nd_ARG00_wstar_SoledadCloud_30min(smax_ARG00_wstar_SoledadCloud_30min_ok);     
    Dact_ARG00_wstar_SoledadCloud_30min_filtered(:,smax_ARG00_wstar_SoledadCloud_30min_ok)                      = Dact_ARG00_wstar_SoledadCloud_30min(smax_ARG00_wstar_SoledadCloud_30min_ok);     
    smax_ARG00_AitAcc_wstar_SoledadCloud_30min_filtered(:,smax_ARG00_AitAcc_wstar_SoledadCloud_30min_ok)        = smax_ARG00_AitAcc_wstar_SoledadCloud_30min(smax_ARG00_AitAcc_wstar_SoledadCloud_30min_ok);     
    Nd_ARG00_AitAcc_wstar_SoledadCloud_30min_filtered(:,smax_ARG00_AitAcc_wstar_SoledadCloud_30min_ok)          = Nd_ARG00_AitAcc_wstar_SoledadCloud_30min(smax_ARG00_AitAcc_wstar_SoledadCloud_30min_ok);          
    Dact_ARG00_AitAcc_wstar_SoledadCloud_30min_filtered(:,smax_ARG00_AitAcc_wstar_SoledadCloud_30min_ok)        = Dact_ARG00_AitAcc_wstar_SoledadCloud_30min(smax_ARG00_AitAcc_wstar_SoledadCloud_30min_ok);         
    seff_CCN_FM120_SoledadCloud_1hr_filtered(:,seff_CCN_FM120_SoledadCloud_1hr_ok)                              = seff_CCN_FM120_SoledadCloud_1hr(seff_CCN_FM120_SoledadCloud_1hr_ok); 
    smax_ARG00_sigma_w_LowCloud_30min_filtered(:,smax_ARG00_sigma_w_LowCloud_30min_ok)                          = smax_ARG00_sigma_w_LowCloud_30min(smax_ARG00_sigma_w_LowCloud_30min_ok);
    smax_ARG00_AitAcc_sigma_w_LowCloud_30min_filtered(:,smax_ARG00_AitAcc_sigma_w_LowCloud_30min_ok)            = smax_ARG00_AitAcc_sigma_w_LowCloud_30min(smax_ARG00_AitAcc_sigma_w_LowCloud_30min_ok); 
    smax_ARG00_wstar_LowCloud_30min_filtered(:,smax_ARG00_wstar_LowCloud_30min_ok)                              = smax_ARG00_wstar_LowCloud_30min(smax_ARG00_wstar_LowCloud_30min_ok); 
    smax_ARG00_AitAcc_wstar_LowCloud_30min_filtered(:,smax_ARG00_AitAcc_wstar_LowCloud_30min_ok)                = smax_ARG00_AitAcc_wstar_LowCloud_30min(smax_ARG00_AitAcc_wstar_LowCloud_30min_ok);   


end


%% Put Soledad Variables on Default Time Grid
close all; clc

min5_timetable = timetable(datetime(time_SoledadCloud_5min', 'ConvertFrom', 'datenum'),...           
                           seff_PSD_Nd_kappa_SoledadPreCloud_5min_filtered',...         
                           seff_CCN_NDROP_SoledadPreCloud_5min_filtered',...
                           cloudID_5min');
min5_retime = retime(min5_timetable, EPCAPE_time_5min, 'mean');     
Pier_seff_PSD_Nd_kappa_SoledadPreCloud_5min = min5_retime.Var1';       
Pier_seff_CCN_NDROP_SoledadPreCloud_5min    = min5_retime.Var2';
Pier_cloudID_5min                           = min5_retime.Var3';



min30_timetable = timetable(datetime(time_SoledadCloud_30min', 'ConvertFrom', 'datenum'),...
                            smax_ARG00_DL_SoledadCloud_30min_filtered',... % 1           
                            smax_ARG00_AitAcc_DL_SoledadCloud_30min_filtered',... % 2         
                            smax_ARG00_KAZR_SoledadCloud_30min_filtered',... % 3            
                            smax_ARG00_AitAcc_KAZR_SoledadCloud_30min_filtered',... % 4
                            cloudID_30min',... % 5
                            seff_DHM_kappa_SoledadCloud_30min_filtered',... % 6             
                            seff_Wang25_SoledadCloud_30min_filtered',... % 7
                            smax_ARG00_sigma_w_SoledadCloud_30min_filtered',... % 8
                            Nd_ARG00_sigma_w_SoledadCloud_30min_filtered',... % 9
                            Dact_ARG00_sigma_w_SoledadCloud_30min_filtered',... % 10
                            smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min_filtered',... % 11
                            Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min_filtered',... % 12
                            Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min_filtered',... % 13  
                            smax_ARG00_wstar_SoledadCloud_30min_filtered',... % 14
                            Nd_ARG00_wstar_SoledadCloud_30min_filtered',... % 15
                            Dact_ARG00_wstar_SoledadCloud_30min_filtered',... % 16
                            smax_ARG00_AitAcc_wstar_SoledadCloud_30min_filtered',... % 17
                            Nd_ARG00_AitAcc_wstar_SoledadCloud_30min_filtered',... % 18
                            Dact_ARG00_AitAcc_wstar_SoledadCloud_30min_filtered',... % 19
                            Nd_ARG00_DL_SoledadCloud_30min_filtered',... % 20
                            Dact_ARG00_DL_SoledadCloud_30min_filtered',... % 21
                            Nd_ARG00_AitAcc_DL_SoledadCloud_30min_filtered',... % 22
                            Dact_ARG00_AitAcc_DL_SoledadCloud_30min_filtered'); % 23

    
min30_retime = retime(min30_timetable, EPCAPE_time_30min, 'mean');
Pier_smax_ARG00_DL_SoledadCloud_30min               = min30_retime.Var1';               
Pier_smax_ARG00_AitAcc_DL_SoledadCloud_30min        = min30_retime.Var2';     
Pier_smax_ARG00_KAZR_SoledadCloud_30min             = min30_retime.Var3';           
Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_30min      = min30_retime.Var4';  
Pier_cloudID_30min                                  = min30_retime.Var5';
Pier_seff_DHM_kappa_SoledadCloud_30min              = min30_retime.Var6';
Pier_seff_Wang25_SoledadCloud_30min                 = min30_retime.Var7';
Pier_smax_ARG00_sigma_w_SoledadCloud_30min          = min30_retime.Var8';
Pier_Nd_ARG00_sigma_w_SoledadCloud_30min            = min30_retime.Var9';
Pier_Dact_ARG00_sigma_w_SoledadCloud_30min          = min30_retime.Var10';
Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min   = min30_retime.Var11';
Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min     = min30_retime.Var12';
Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min   = min30_retime.Var13';
Pier_smax_ARG00_wstar_SoledadCloud_30min            = min30_retime.Var14';
Pier_Nd_ARG00_wstar_SoledadCloud_30min              = min30_retime.Var15';
Pier_Dact_ARG00_wstar_SoledadCloud_30min            = min30_retime.Var16';
Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_30min     = min30_retime.Var17';
Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_30min       = min30_retime.Var18';
Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_30min     = min30_retime.Var19';
Pier_Nd_ARG00_DL_SoledadCloud_30min                 = min30_retime.Var20';
Pier_Dact_ARG00_DL_SoledadCloud_30min               = min30_retime.Var21';
Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_30min          = min30_retime.Var22';
Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_30min        = min30_retime.Var23';

hr_timetable = timetable(datetime(time_SoledadCloud_1hr', 'ConvertFrom', 'datenum'), ...
                         seff_CCN_NDROP_SoledadCloud_1hr_filtered',...             
                         seff_NHM_CCN_SoledadCloud_1hr_filtered',...
                         cloudID_1hr',...
                         seff_CCN_FM120_SoledadCloud_1hr_filtered');
hr_retime = retime(hr_timetable, EPCAPE_time_1hr, 'mean');
Pier_seff_CCN_NDROP_SoledadCloud_1hr = hr_retime.Var1';            
Pier_seff_NHM_CCN_SoledadCloud_1hr   = hr_retime.Var2';
Pier_cloudID_1hr                     = hr_retime.Var3';
Pier_seff_CCN_FM120_SoledadCloud_1hr = hr_retime.Var4';


%% Average Up Data
close all; clc

min5_timetable = timetable(EPCAPE_time_5min', ...  
                           Pier_seff_PSD_Nd_kappa_SoledadPreCloud_5min',...       
                           Pier_seff_CCN_NDROP_SoledadPreCloud_5min');


min30_timetable = timetable(EPCAPE_time_30min',...
                            smax_ARG00_DL_LowCloud_30min_filtered',...  % 1              
                            smax_ARG00_AitAcc_DL_LowCloud_30min_filtered',...  % 2
                            smax_ARG00_KAZR_LowCloud_30min_filtered',... % 3                
                            smax_ARG00_AitAcc_KAZR_LowCloud_30min_filtered',... % 4
                            seff_DHM_kappa_LowCloud_30min_filtered',... % 5
                            seff_Wang25_LowCloud_30min_filtered',... % 6
                            Pier_seff_DHM_kappa_SoledadCloud_30min',... % 7
                            Pier_seff_Wang25_SoledadCloud_30min',... % 8
                            Pier_smax_ARG00_DL_SoledadCloud_30min',... % 9           
                            Pier_smax_ARG00_AitAcc_DL_SoledadCloud_30min',... % 10   
                            Pier_smax_ARG00_KAZR_SoledadCloud_30min',... % 11           
                            Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_30min',... % 12
                            Pier_smax_ARG00_sigma_w_SoledadCloud_30min',... % 13
                            Pier_Nd_ARG00_sigma_w_SoledadCloud_30min',... % 14
                            Pier_Dact_ARG00_sigma_w_SoledadCloud_30min',... % 15
                            Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min',... % 16
                            Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min',... % 17
                            Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min',... % 18
                            Pier_smax_ARG00_wstar_SoledadCloud_30min',... % 19
                            Pier_Nd_ARG00_wstar_SoledadCloud_30min',... % 20
                            Pier_Dact_ARG00_wstar_SoledadCloud_30min',... % 21
                            Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_30min',... % 22
                            Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_30min',... % 23
                            Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_30min',... % 24
                            Pier_Nd_ARG00_DL_SoledadCloud_30min',... % 25
                            Pier_Dact_ARG00_DL_SoledadCloud_30min',... % 26
                            Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_30min',... % 27
                            Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_30min',... % 28                           
                            smax_ARG00_sigma_w_LowCloud_30min_filtered',... % 29
                            smax_ARG00_AitAcc_sigma_w_LowCloud_30min_filtered',... % 30
                            smax_ARG00_wstar_LowCloud_30min_filtered',... % 31
                            smax_ARG00_AitAcc_wstar_LowCloud_30min_filtered'); % 32
Pier_smax_ARG00_DL_LowCloud_30min             = min30_timetable.Var1';              
Pier_smax_ARG00_AitAcc_DL_LowCloud_30min      = min30_timetable.Var2';     
Pier_smax_ARG00_KAZR_LowCloud_30min           = min30_timetable.Var3';                      
Pier_smax_ARG00_AitAcc_KAZR_LowCloud_30min    = min30_timetable.Var4';     
Pier_seff_DHM_kappa_LowCloud_30min            = min30_timetable.Var5'; 
Pier_seff_Wang25_LowCloud_30min               = min30_timetable.Var6'; 
Pier_smax_ARG00_sigma_w_LowCloud_30min        = min30_timetable.Var29';
Pier_smax_ARG00_AitAcc_sigma_w_LowCloud_30min = min30_timetable.Var30';
Pier_smax_ARG00_wstar_LowCloud_30min          = min30_timetable.Var31';
Pier_smax_ARG00_AitAcc_wstar_LowCloud_30min   = min30_timetable.Var32';



hr_timetable = timetable(EPCAPE_time_1hr',...
                         seff_CCN_NDROP_LowCloud_1hr_filtered',...
                         seff_NHM_CCN_LowCloud_1hr_filtered',...
                         Pier_seff_CCN_NDROP_SoledadCloud_1hr',...        
                         Pier_seff_NHM_CCN_SoledadCloud_1hr',...
                         Pier_seff_CCN_FM120_SoledadCloud_1hr');
Pier_seff_CCN_NDROP_LowCloud_1hr = hr_timetable.Var1';
Pier_seff_NHM_CCN_LowCloud_1hr   = hr_timetable.Var2';


% average 5 minute to 30 min
min5_retime_30min = retime(min5_timetable, EPCAPE_time_30min, 'mean');  
Pier_seff_PSD_Nd_kappa_SoledadPreCloud_30min = min5_retime_30min.Var1';     
Pier_seff_CCN_NDROP_SoledadPreCloud_30min    = min5_retime_30min.Var2';                        

% average 5 minute to 1hr
min5_retime_1hr = retime(min5_timetable, EPCAPE_time_1hr, 'mean');  
Pier_seff_PSD_Nd_kappa_SoledadPreCloud_1hr = min5_retime_1hr.Var1';     
Pier_seff_CCN_NDROP_SoledadPreCloud_1hr    = min5_retime_1hr.Var2'; 

% average 5 minute to 2 hr
min5_retime_2hr = retime(min5_timetable, EPCAPE_time_2hr, 'mean');  
Pier_seff_PSD_Nd_kappa_SoledadPreCloud_2hr = min5_retime_2hr.Var1';     
Pier_seff_CCN_NDROP_SoledadPreCloud_2hr    = min5_retime_2hr.Var2'; 


% average 30 min to 1 hr
min30_retime_1hr = retime(min30_timetable, EPCAPE_time_1hr, 'mean');
Pier_smax_ARG00_DL_LowCloud_1hr                 = min30_retime_1hr.Var1';              
Pier_smax_ARG00_AitAcc_DL_LowCloud_1hr          = min30_retime_1hr.Var2';     
Pier_smax_ARG00_KAZR_LowCloud_1hr               = min30_retime_1hr.Var3';                      
Pier_smax_ARG00_AitAcc_KAZR_LowCloud_1hr        = min30_retime_1hr.Var4';     
Pier_seff_DHM_kappa_LowCloud_1hr                = min30_retime_1hr.Var5'; 
Pier_seff_Wang25_LowCloud_1hr                   = min30_retime_1hr.Var6';
Pier_seff_DHM_kappa_SoledadCloud_1hr            = min30_retime_1hr.Var7'; 
Pier_seff_Wang25_SoledadCloud_1hr               = min30_retime_1hr.Var8';
Pier_smax_ARG00_DL_SoledadCloud_1hr             = min30_retime_1hr.Var9';           
Pier_smax_ARG00_AitAcc_DL_SoledadCloud_1hr      = min30_retime_1hr.Var10';      
Pier_smax_ARG00_KAZR_SoledadCloud_1hr           = min30_retime_1hr.Var11';            
Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_1hr    = min30_retime_1hr.Var12'; 
Pier_smax_ARG00_sigma_w_SoledadCloud_1hr        = min30_retime_1hr.Var13'; 
Pier_Nd_ARG00_sigma_w_SoledadCloud_1hr          = min30_retime_1hr.Var14'; 
Pier_Dact_ARG00_sigma_w_SoledadCloud_1hr        = min30_retime_1hr.Var15'; 
Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_1hr = min30_retime_1hr.Var16'; 
Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_1hr   = min30_retime_1hr.Var17'; 
Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_1hr = min30_retime_1hr.Var18'; 
Pier_smax_ARG00_wstar_SoledadCloud_1hr          = min30_retime_1hr.Var19'; 
Pier_Nd_ARG00_wstar_SoledadCloud_1hr            = min30_retime_1hr.Var20'; 
Pier_Dact_ARG00_wstar_SoledadCloud_1hr          = min30_retime_1hr.Var21'; 
Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_1hr   = min30_retime_1hr.Var22'; 
Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_1hr     = min30_retime_1hr.Var23'; 
Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_1hr   = min30_retime_1hr.Var24'; 
Pier_Nd_ARG00_DL_SoledadCloud_1hr               = min30_retime_1hr.Var25'; 
Pier_Dact_ARG00_DL_SoledadCloud_1hr             = min30_retime_1hr.Var26'; 
Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_1hr        = min30_retime_1hr.Var27'; 
Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_1hr      = min30_retime_1hr.Var28'; 
Pier_smax_ARG00_sigma_w_LowCloud_1hr            = min30_retime_1hr.Var29'; 
Pier_smax_ARG00_AitAcc_sigma_w_LowCloud_1hr     = min30_retime_1hr.Var30'; 
Pier_smax_ARG00_wstar_LowCloud_1hr              = min30_retime_1hr.Var31'; 
Pier_smax_ARG00_AitAcc_wstar_LowCloud_1hr       = min30_retime_1hr.Var32'; 

% average 30 min to 2hr
min30_retime_2hr = retime(min30_timetable, EPCAPE_time_2hr, 'mean');
Pier_smax_ARG00_DL_LowCloud_2hr                 = min30_retime_2hr.Var1';              
Pier_smax_ARG00_AitAcc_DL_LowCloud_2hr          = min30_retime_2hr.Var2';     
Pier_smax_ARG00_KAZR_LowCloud_2hr               = min30_retime_2hr.Var3';                      
Pier_smax_ARG00_AitAcc_KAZR_LowCloud_2hr        = min30_retime_2hr.Var4';     
Pier_seff_DHM_kappa_LowCloud_2hr                = min30_retime_2hr.Var5'; 
Pier_seff_Wang25_LowCloud_2hr                   = min30_retime_2hr.Var6';
Pier_seff_DHM_kappa_SoledadCloud_2hr            = min30_retime_2hr.Var7'; 
Pier_seff_Wang25_SoledadCloud_2hr               = min30_retime_2hr.Var8';
Pier_smax_ARG00_DL_SoledadCloud_2hr             = min30_retime_2hr.Var9';           
Pier_smax_ARG00_AitAcc_DL_SoledadCloud_2hr      = min30_retime_2hr.Var10';      
Pier_smax_ARG00_KAZR_SoledadCloud_2hr           = min30_retime_2hr.Var11';            
Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_2hr    = min30_retime_2hr.Var12';  
Pier_smax_ARG00_sigma_w_SoledadCloud_2hr        = min30_retime_2hr.Var13'; 
Pier_Nd_ARG00_sigma_w_SoledadCloud_2hr          = min30_retime_2hr.Var14'; 
Pier_Dact_ARG00_sigma_w_SoledadCloud_2hr        = min30_retime_2hr.Var15'; 
Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_2hr = min30_retime_2hr.Var16'; 
Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_2hr   = min30_retime_2hr.Var17'; 
Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_2hr = min30_retime_2hr.Var18'; 
Pier_smax_ARG00_wstar_SoledadCloud_2hr          = min30_retime_2hr.Var19'; 
Pier_Nd_ARG00_wstar_SoledadCloud_2hr            = min30_retime_2hr.Var20'; 
Pier_Dact_ARG00_wstar_SoledadCloud_2hr          = min30_retime_2hr.Var21'; 
Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_2hr   = min30_retime_2hr.Var22'; 
Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_2hr     = min30_retime_2hr.Var23'; 
Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_2hr   = min30_retime_2hr.Var24'; 
Pier_Nd_ARG00_DL_SoledadCloud_2hr               = min30_retime_2hr.Var25'; 
Pier_Dact_ARG00_DL_SoledadCloud_2hr             = min30_retime_2hr.Var26'; 
Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_2hr        = min30_retime_2hr.Var27'; 
Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_2hr      = min30_retime_2hr.Var28';
Pier_smax_ARG00_sigma_w_LowCloud_2hr            = min30_retime_2hr.Var29'; 
Pier_smax_ARG00_AitAcc_sigma_w_LowCloud_2hr     = min30_retime_2hr.Var30'; 
Pier_smax_ARG00_wstar_LowCloud_2hr              = min30_retime_2hr.Var31'; 
Pier_smax_ARG00_AitAcc_wstar_LowCloud_2hr       = min30_retime_2hr.Var32';

% average 1 hr to 2hr
hr_retime_2hr = retime(hr_timetable, EPCAPE_time_2hr, 'mean');
Pier_seff_CCN_NDROP_LowCloud_2hr     = hr_retime_2hr.Var1';
Pier_seff_NHM_CCN_LowCloud_2hr       = hr_retime_2hr.Var2';
Pier_seff_CCN_NDROP_SoledadCloud_2hr = hr_retime_2hr.Var3';       
Pier_seff_NHM_CCN_SoledadCloud_2hr   = hr_retime_2hr.Var4';
Pier_seff_CCN_FM120_SoledadCloud_2hr = hr_retime_2hr.Var5';



%% Get Cloud Event Statistics 
close all; clc

% empty matrices to fill
Pier_seff_DHM_kappa_SoledadCloud_stat               = NaN(length(cloud_starttime),5);
Pier_seff_Wang25_SoledadCloud_stat                  = NaN(length(cloud_starttime),5);
Pier_seff_PSD_Nd_kappa_SoledadPreCloud_stat         = NaN(length(cloud_starttime), 5);
Pier_seff_CCN_NDROP_SoledadPreCloud_stat            = NaN(length(cloud_starttime), 5);
Pier_smax_ARG00_DL_SoledadCloud_stat                = NaN(length(cloud_starttime),5);
Pier_smax_ARG00_AitAcc_DL_SoledadCloud_stat         = NaN(length(cloud_starttime),5);
Pier_smax_ARG00_KAZR_SoledadCloud_stat              = NaN(length(cloud_starttime),5);
Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_stat       = NaN(length(cloud_starttime),5);
Pier_seff_CCN_NDROP_SoledadCloud_stat               = NaN(length(cloud_starttime),5);
Pier_seff_NHM_CCN_SoledadCloud_stat                 = NaN(length(cloud_starttime),5);
Pier_smax_ARG00_sigma_w_SoledadCloud_stat           = NaN(length(cloud_starttime),5);
Pier_Nd_ARG00_sigma_w_SoledadCloud_stat             = NaN(length(cloud_starttime),5);
Pier_Dact_ARG00_sigma_w_SoledadCloud_stat           = NaN(length(cloud_starttime),5);
Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_stat    = NaN(length(cloud_starttime),5);
Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_stat      = NaN(length(cloud_starttime),5);
Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_stat    = NaN(length(cloud_starttime),5);
Pier_smax_ARG00_wstar_SoledadCloud_stat             = NaN(length(cloud_starttime),5);
Pier_Nd_ARG00_wstar_SoledadCloud_stat               = NaN(length(cloud_starttime),5);
Pier_Dact_ARG00_wstar_SoledadCloud_stat             = NaN(length(cloud_starttime),5);
Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_stat      = NaN(length(cloud_starttime),5);
Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_stat        = NaN(length(cloud_starttime),5);
Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_stat      = NaN(length(cloud_starttime),5);
Pier_Nd_ARG00_DL_SoledadCloud_stat                  = NaN(length(cloud_starttime),5);
Pier_Dact_ARG00_DL_SoledadCloud_stat                = NaN(length(cloud_starttime),5);
Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_stat           = NaN(length(cloud_starttime),5);
Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_stat         = NaN(length(cloud_starttime),5);
Pier_seff_CCN_FM120_SoledadCloud_stat               = NaN(length(cloud_starttime),5);

% [Mean, Median, Min, Max, stdev]
for i = 1:length(cloud_starttime)

    if i == 17
    elseif i == 21
    elseif i == 79
    elseif i == 90
    else
    get_cloudID_5min  = find(Pier_cloudID_5min == i);
    get_cloudID_30min = find(Pier_cloudID_30min == i);
    get_cloudID_1hr   = find(Pier_cloudID_1hr == i);

    %%%%%%%% 5 minutes %%%%%%%
    Pier_seff_PSD_Nd_kappa_SoledadPreCloud_stat(i,:) = [nanmean(Pier_seff_PSD_Nd_kappa_SoledadPreCloud_5min(get_cloudID_5min)), ...
                                                        nanmedian(Pier_seff_PSD_Nd_kappa_SoledadPreCloud_5min(get_cloudID_5min)), ...
                                                        nanmin(Pier_seff_PSD_Nd_kappa_SoledadPreCloud_5min(get_cloudID_5min)), ...
                                                        nanmax(Pier_seff_PSD_Nd_kappa_SoledadPreCloud_5min(get_cloudID_5min)), ...
                                                        nanstd(Pier_seff_PSD_Nd_kappa_SoledadPreCloud_5min(get_cloudID_5min))]; 

    Pier_seff_CCN_NDROP_SoledadPreCloud_stat(i,:) = [nanmean(Pier_seff_CCN_NDROP_SoledadPreCloud_5min(get_cloudID_5min)), ...
                                                     nanmedian(Pier_seff_CCN_NDROP_SoledadPreCloud_5min(get_cloudID_5min)), ...
                                                     nanmin(Pier_seff_CCN_NDROP_SoledadPreCloud_5min(get_cloudID_5min)), ...
                                                     nanmax(Pier_seff_CCN_NDROP_SoledadPreCloud_5min(get_cloudID_5min)), ...
                                                     nanstd(Pier_seff_CCN_NDROP_SoledadPreCloud_5min(get_cloudID_5min))];  


    %%%%%%%% 30 minutes %%%%%%%
    Pier_smax_ARG00_DL_SoledadCloud_stat(i,:)  = [nanmean(Pier_smax_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                  nanmedian(Pier_smax_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                  nanmin(Pier_smax_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                  nanmax(Pier_smax_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                  nanstd(Pier_smax_ARG00_DL_SoledadCloud_30min(get_cloudID_30min))];  
        
    Pier_smax_ARG00_AitAcc_DL_SoledadCloud_stat(i,:)  = [nanmean(Pier_smax_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanmedian(Pier_smax_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanmin(Pier_smax_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanmax(Pier_smax_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanstd(Pier_smax_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min))];  
              
    Pier_smax_ARG00_KAZR_SoledadCloud_stat(i,:)  = [nanmean(Pier_smax_ARG00_KAZR_SoledadCloud_30min(get_cloudID_30min)), ...
                                                    nanmedian(Pier_smax_ARG00_KAZR_SoledadCloud_30min(get_cloudID_30min)), ...
                                                    nanmin(Pier_smax_ARG00_KAZR_SoledadCloud_30min(get_cloudID_30min)), ...
                                                    nanmax(Pier_smax_ARG00_KAZR_SoledadCloud_30min(get_cloudID_30min)), ...
                                                    nanstd(Pier_smax_ARG00_KAZR_SoledadCloud_30min(get_cloudID_30min))];  
                  
    Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_stat(i,:)  = [nanmean(Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_30min(get_cloudID_30min)), ...
                                                           nanmedian(Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_30min(get_cloudID_30min)), ...
                                                           nanmin(Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_30min(get_cloudID_30min)), ...
                                                           nanmax(Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_30min(get_cloudID_30min)), ...
                                                           nanstd(Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_30min(get_cloudID_30min))];  

     Pier_seff_DHM_kappa_SoledadCloud_stat(i,:)  = [nanmean(Pier_seff_DHM_kappa_SoledadCloud_30min(get_cloudID_30min)), ...
                                                    nanmedian(Pier_seff_DHM_kappa_SoledadCloud_30min(get_cloudID_30min)), ...
                                                    nanmin(Pier_seff_DHM_kappa_SoledadCloud_30min(get_cloudID_30min)), ...
                                                    nanmax(Pier_seff_DHM_kappa_SoledadCloud_30min(get_cloudID_30min)), ...
                                                    nanstd(Pier_seff_DHM_kappa_SoledadCloud_30min(get_cloudID_30min))]; 

     Pier_seff_Wang25_SoledadCloud_stat(i,:)  = [nanmean(Pier_seff_Wang25_SoledadCloud_30min(get_cloudID_30min)), ...
                                                 nanmedian(Pier_seff_Wang25_SoledadCloud_30min(get_cloudID_30min)), ...
                                                 nanmin(Pier_seff_Wang25_SoledadCloud_30min(get_cloudID_30min)), ...
                                                 nanmax(Pier_seff_Wang25_SoledadCloud_30min(get_cloudID_30min)), ...
                                                 nanstd(Pier_seff_Wang25_SoledadCloud_30min(get_cloudID_30min))];  


    Pier_smax_ARG00_sigma_w_SoledadCloud_stat(i,:)  = [nanmean(Pier_smax_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmedian(Pier_smax_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmin(Pier_smax_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmax(Pier_smax_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanstd(Pier_smax_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min))];  

    Pier_Nd_ARG00_sigma_w_SoledadCloud_stat(i,:)  = [nanmean(Pier_Nd_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmedian(Pier_Nd_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmin(Pier_Nd_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmax(Pier_Nd_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanstd(Pier_Nd_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min))];  

    Pier_Dact_ARG00_sigma_w_SoledadCloud_stat(i,:)  = [nanmean(Pier_Dact_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmedian(Pier_Dact_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmin(Pier_Dact_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmax(Pier_Dact_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanstd(Pier_Dact_ARG00_sigma_w_SoledadCloud_30min(get_cloudID_30min))];  

    
    Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_stat(i,:)  = [nanmean(Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                              nanmedian(Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                              nanmin(Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                              nanmax(Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                              nanstd(Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min))];  

    Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_stat(i,:)  = [nanmean(Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanmedian(Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanmin(Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanmax(Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanstd(Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min))];  

    Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_stat(i,:)  = [nanmean(Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                              nanmedian(Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                              nanmin(Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                              nanmax(Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min)), ...
                                                              nanstd(Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min(get_cloudID_30min))];  

    Pier_smax_ARG00_wstar_SoledadCloud_stat(i,:)  = [nanmean(Pier_smax_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                     nanmedian(Pier_smax_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                     nanmin(Pier_smax_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                     nanmax(Pier_smax_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                     nanstd(Pier_smax_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min))]; 

    Pier_Nd_ARG00_wstar_SoledadCloud_stat(i,:)  = [nanmean(Pier_Nd_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                   nanmedian(Pier_Nd_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                   nanmin(Pier_Nd_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                   nanmax(Pier_Nd_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                   nanstd(Pier_Nd_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min))]; 
    
    Pier_Dact_ARG00_wstar_SoledadCloud_stat(i,:)  = [nanmean(Pier_Dact_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                     nanmedian(Pier_Dact_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                     nanmin(Pier_Dact_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                     nanmax(Pier_Dact_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                     nanstd(Pier_Dact_ARG00_wstar_SoledadCloud_30min(get_cloudID_30min))]; 
    
    Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_stat(i,:)  = [nanmean(Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanmedian(Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanmin(Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanmax(Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanstd(Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min))]; 
    
    Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_stat(i,:)  = [nanmean(Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanmedian(Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanmin(Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanmax(Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanstd(Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min))]; 
    
    Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_stat(i,:)  = [nanmean(Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanmedian(Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanmin(Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanmax(Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min)), ...
                                                            nanstd(Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_30min(get_cloudID_30min))]; 
    
    Pier_Nd_ARG00_DL_SoledadCloud_stat(i,:)  = [nanmean(Pier_Nd_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                nanmedian(Pier_Nd_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                nanmin(Pier_Nd_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                nanmax(Pier_Nd_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                nanstd(Pier_Nd_ARG00_DL_SoledadCloud_30min(get_cloudID_30min))]; 
    
    Pier_Dact_ARG00_DL_SoledadCloud_stat(i,:)  = [nanmean(Pier_Dact_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                  nanmedian(Pier_Dact_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                  nanmin(Pier_Dact_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                  nanmax(Pier_Dact_ARG00_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                  nanstd(Pier_Dact_ARG00_DL_SoledadCloud_30min(get_cloudID_30min))]; 
    
    Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_stat(i,:)  = [nanmean(Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmedian(Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmin(Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanmax(Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                       nanstd(Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min))]; 
    
    Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_stat(i,:)  = [nanmean(Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanmedian(Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanmin(Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanmax(Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min)), ...
                                                         nanstd(Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_30min(get_cloudID_30min))]; 



        
    %%%%%%%% 1 hr %%%%%%%
    Pier_seff_CCN_NDROP_SoledadCloud_stat(i,:)  = [nanmean(Pier_seff_CCN_NDROP_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                   nanmedian(Pier_seff_CCN_NDROP_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                   nanmin(Pier_seff_CCN_NDROP_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                   nanmax(Pier_seff_CCN_NDROP_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                   nanstd(Pier_seff_CCN_NDROP_SoledadCloud_1hr(get_cloudID_1hr))];  
    
    Pier_seff_NHM_CCN_SoledadCloud_stat(i,:)  = [nanmean(Pier_seff_NHM_CCN_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                 nanmedian(Pier_seff_NHM_CCN_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                 nanmin(Pier_seff_NHM_CCN_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                 nanmax(Pier_seff_NHM_CCN_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                 nanstd(Pier_seff_NHM_CCN_SoledadCloud_1hr(get_cloudID_1hr))];  


    Pier_seff_CCN_FM120_SoledadCloud_stat(i,:)  = [nanmean(Pier_seff_CCN_FM120_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                   nanmedian(Pier_seff_CCN_FM120_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                   nanmin(Pier_seff_CCN_FM120_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                   nanmax(Pier_seff_CCN_FM120_SoledadCloud_1hr(get_cloudID_1hr)), ...
                                                   nanstd(Pier_seff_CCN_FM120_SoledadCloud_1hr(get_cloudID_1hr))];  

    end

end



%% Kohler Wet Diameter from Supersaturations (only the selected ones)
close all; clc

% thermodynamic constants
sigma_sa = 0.072; % surface tension of the solution/air interface, J/m2
M_w      = 0.018015; % molecular weight of water, kg/mol
rho_w    = 997.1; % density of water, kg/m3
R        = 8.315; % universal gas constant, J/mol/K
T        = 298.15; % temperature
kappa    = 0.3; % example kappa

% wet diameters
Dwet   = logspace(log10(60),log10(50000),500) .* (1e-9); % wet diameter that covers relevant size range, m

Dd = 0.150e-6;
s_check = (0.02 ./ 100) + 1;


S = ((Dwet.^3 - Dd.^3) ./ ...
    (Dwet.^3 - (Dd.^3 .* (1 - kappa)))) .* ...
    exp((4 .* sigma_sa .* M_w) ./ (R .* T .* rho_w .* Dwet));
Dwet_look = Dwet(Dwet>Dd);
S_look    = S(Dwet>Dd);
Dwet_c_idx = find(S_look >= s_check, 1, 'first');
Dwet_c = Dwet_look(Dwet_c_idx) .* (1e6);

S(Dwet<Dd)    = NaN;
Dwet(Dwet<Dd) = NaN;

semilogx(Dwet.*(1e6), (S-1).*100, 'k', 'LineWidth', 3); xline(0.12); yline(0);
ylim([-0.2 1.0])

%% Save Data 
close all; clc


% save data to mat file
save_filename = strcat(data_out_dir, 'EPCAPE_Pier_supersaturation_v5b', '.mat');

save(save_filename,...
    'EPCAPE_time_1min',...
    'EPCAPE_time_5min',...
    'EPCAPE_time_10min',...
    'EPCAPE_time_1hr',...
    'EPCAPE_time_2hr',...
    'EPCAPE_time_datenum_1min',...
    'EPCAPE_time_datenum_5min',...
    'EPCAPE_time_datenum_30min',...
    'EPCAPE_time_datenum_1hr',...
    'EPCAPE_time_datenum_2hr',...
    'Pier_seff_PSD_Nd_kappa_SoledadPreCloud_5min',...       
    'Pier_seff_CCN_NDROP_SoledadPreCloud_5min',...
    'Pier_smax_ARG00_DL_LowCloud_30min',...             
    'Pier_smax_ARG00_AitAcc_DL_LowCloud_30min',...     
    'Pier_smax_ARG00_KAZR_LowCloud_30min',...                          
    'Pier_smax_ARG00_AitAcc_KAZR_LowCloud_30min',...    
    'Pier_seff_DHM_kappa_LowCloud_30min',...    
    'Pier_seff_Wang25_LowCloud_30min',...    
    'Pier_seff_DHM_kappa_SoledadCloud_30min',...
    'Pier_seff_Wang25_SoledadCloud_30min',...
    'Pier_smax_ARG00_DL_SoledadCloud_30min',...              
    'Pier_smax_ARG00_AitAcc_DL_SoledadCloud_30min',...     
    'Pier_smax_ARG00_KAZR_SoledadCloud_30min',...            
    'Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_30min',...
    'Pier_seff_CCN_NDROP_LowCloud_1hr',...
    'Pier_seff_NHM_CCN_LowCloud_1hr',...
    'Pier_seff_PSD_Nd_kappa_SoledadPreCloud_30min',...   
    'Pier_seff_CCN_NDROP_SoledadPreCloud_30min',...                       
    'Pier_seff_PSD_Nd_kappa_SoledadPreCloud_1hr',...    
    'Pier_seff_CCN_NDROP_SoledadPreCloud_1hr',...
    'Pier_seff_PSD_Nd_kappa_SoledadPreCloud_2hr',...     
    'Pier_seff_CCN_NDROP_SoledadPreCloud_2hr',...
    'Pier_smax_ARG00_DL_LowCloud_1hr',...             
    'Pier_smax_ARG00_AitAcc_DL_LowCloud_1hr',...    
    'Pier_smax_ARG00_KAZR_LowCloud_1hr',...                    
    'Pier_smax_ARG00_AitAcc_KAZR_LowCloud_1hr',...    
    'Pier_seff_DHM_kappa_LowCloud_1hr',...
    'Pier_seff_Wang25_LowCloud_1hr',...
    'Pier_seff_DHM_kappa_SoledadCloud_1hr',...
    'Pier_seff_Wang25_SoledadCloud_1hr',...
    'Pier_smax_ARG00_DL_SoledadCloud_1hr',...          
    'Pier_smax_ARG00_AitAcc_DL_SoledadCloud_1hr',...     
    'Pier_smax_ARG00_KAZR_SoledadCloud_1hr',...          
    'Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_1hr',... 
    'Pier_smax_ARG00_DL_LowCloud_2hr',...             
    'Pier_smax_ARG00_AitAcc_DL_LowCloud_2hr',...    
    'Pier_smax_ARG00_KAZR_LowCloud_2hr',...                     
    'Pier_smax_ARG00_AitAcc_KAZR_LowCloud_2hr',...   
    'Pier_seff_DHM_kappa_LowCloud_2hr',...
    'Pier_seff_Wang25_LowCloud_2hr',...
    'Pier_seff_DHM_kappa_SoledadCloud_2hr',... 
    'Pier_seff_Wang25_SoledadCloud_2hr',...
    'Pier_smax_ARG00_DL_SoledadCloud_2hr',...          
    'Pier_smax_ARG00_AitAcc_DL_SoledadCloud_2hr',...    
    'Pier_smax_ARG00_KAZR_SoledadCloud_2hr',...            
    'Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_2hr',...
    'Pier_seff_CCN_NDROP_LowCloud_2hr',...
    'Pier_seff_NHM_CCN_LowCloud_2hr',...
    'Pier_seff_CCN_NDROP_SoledadCloud_2hr',...      
    'Pier_seff_NHM_CCN_SoledadCloud_2hr',...
    'Pier_seff_DHM_kappa_SoledadCloud_stat',...
    'Pier_seff_Wang25_SoledadCloud_stat',...
    'Pier_seff_PSD_Nd_kappa_SoledadPreCloud_stat',...
    'Pier_seff_CCN_NDROP_SoledadPreCloud_stat',...
    'Pier_smax_ARG00_DL_SoledadCloud_stat',...
    'Pier_smax_ARG00_AitAcc_DL_SoledadCloud_stat',...
    'Pier_smax_ARG00_KAZR_SoledadCloud_stat',...
    'Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_stat',...
    'Pier_seff_CCN_NDROP_SoledadCloud_stat',...
    'Pier_seff_NHM_CCN_SoledadCloud_stat',...
    'Pier_kappa_precloud',...
    'CCN_precloud',...
    'Pier_ss_N_precloud',...
    'Pier_ss_diam_precloud',...
    'Pier_ss_gsd_precloud',...
    'Pier_acc_N_precloud',...
    'Pier_acc_diam_precloud',...
    'Pier_acc_gsd_precloud',...
    'Pier_ait_N_precloud',...
    'Pier_ait_diam_precloud',...
    'Pier_ait_gsd_precloud',...
    'interpsonde_temp_precloud',...
    'interpsonde_pres_precloud',...
    'DL_pier_cbh_precloud',...
    'DL_pier_cbw25_precloud',...
    'DL_pier_cbw50_precloud',...
    'DL_pier_cbw75_precloud',...
    'KAZR_Vd_precloud',...
    'Pier_DHM_precloud',...
    'Pier_NHM_precloud',...
    'Pier_SMPS_NSD_precloud',...
    'Pier_kappa_cloud',...
    'CCN_cloud',...
    'NDROP_cloud',...
    'Pier_ss_N_cloud',...
    'Pier_ss_diam_cloud',...
    'Pier_ss_gsd_cloud',...
    'Pier_acc_N_cloud',...
    'Pier_acc_diam_cloud',...
    'Pier_acc_gsd_cloud',...
    'Pier_ait_N_cloud',...
    'Pier_ait_diam_cloud',...
    'Pier_ait_gsd_cloud',...
    'interpsonde_temp_cloud',...
    'interpsonde_pres_cloud',...
    'DL_pier_cbh_cloud',...
    'DL_pier_cbw25_cloud',...
    'DL_pier_cbw50_cloud',...
    'DL_pier_cbw75_cloud',...
    'KAZR_Vd_cloud',...
    'Pier_DHM_cloud',...
    'Pier_NHM_cloud',...
    'Pier_SMPS_NSD_cloud',...
    'FM120_DSD_cloud',...
    'NDROP_LWP_cloud',...
    'NDROP_tauc_cloud',...
    'NDROP_CTH_cloud',...
    'NDROP_CBH_cloud',...
    'NDROP_cloud_dz_cloud',...
    'Pier_kappa_postcloud',...
    'CCN_postcloud',...
    'Pier_ss_N_postcloud',...
    'Pier_ss_diam_postcloud',...
    'Pier_ss_gsd_postcloud',...
    'Pier_acc_N_postcloud',...
    'Pier_acc_diam_postcloud',...
    'Pier_acc_gsd_postcloud',...
    'Pier_ait_N_postcloud',...
    'Pier_ait_diam_postcloud',...
    'Pier_ait_gsd_postcloud',...
    'interpsonde_temp_postcloud',...
    'interpsonde_pres_postcloud',...
    'DL_pier_cbh_postcloud',...
    'DL_pier_cbw25_postcloud',...
    'DL_pier_cbw50_postcloud',...
    'DL_pier_cbw75_postcloud',...
    'KAZR_Vd_postcloud',...
    'Pier_DHM_postcloud',...
    'Pier_NHM_postcloud',...
    'Pier_SMPS_NSD_postcloud',...
    'TSI_CF_retime_1hr',...
    'TSI_CF_retime_30min',...
    'TSI_CF_retime_5min',...
    'TSI_CF_retime_2hr',...
    'NDROP_tauc_retime_5min',...
    'NDROP_lwp_meas_retime_5min',...
    'NDROP_CTH_retime_5min',...
    'NDROP_CBH_retime_5min',...
    'NDROP_cloud_dz_retime_5min',...
    'NDROP_Nd_retime_5min',...
    'NDROP_tauc_retime_1hr',...
    'NDROP_lwp_meas_retime_1hr',...
    'NDROP_CTH_retime_1hr',...
    'NDROP_CBH_retime_1hr',...
    'NDROP_cloud_dz_retime_1hr',...
    'NDROP_Nd_retime_1hr',...
    'NDROP_tauc_retime_30min',...
    'NDROP_lwp_meas_retime_30min',...
    'NDROP_CTH_retime_30min',...
    'NDROP_CBH_retime_30min',...
    'NDROP_cloud_dz_retime_30min',...
    'NDROP_Nd_retime_30min',...
    'NDROP_tauc_retime_2hr',...
    'NDROP_lwp_meas_retime_2hr',...
    'NDROP_CTH_retime_2hr',...
    'NDROP_CBH_retime_2hr',...
    'NDROP_cloud_dz_retime_2hr',...
    'NDROP_Nd_retime_2hr',...
    'Pier_kappa_30min',...
    'Pier_CCN_corrected_retime_1hr',...
    'DL_pier_cbh_retime_1hr',...
    'DL_pier_cbw25_retime_1hr',...
    'DL_pier_cbw50_retime_1hr',...
    'DL_pier_cbw75_retime_1hr',...
    'DL_pier_cbwvar_interp_retime_1hr',...
    'DL_pier_cbh_retime_30min',...
    'DL_pier_cbw25_retime_30min',...
    'DL_pier_cbw50_retime_30min',...
    'DL_pier_cbw75_retime_30min',...
    'DL_pier_cbwvar_interp_retime_30min',...
    'DL_pier_cbh_retime_2hr',...
    'DL_pier_cbw25_retime_2hr',...
    'DL_pier_cbw50_retime_2hr',...
    'DL_pier_cbw75_retime_2hr',...
    'DL_pier_cbwvar_interp_retime_2hr',...
    'Pier_ss_N_Bi_5min',...
    'Pier_ss_diam_Bi_5min',...
    'Pier_ss_gsd_Bi_5min',...
    'Pier_acc_N_Bi_5min',...
    'Pier_acc_diam_Bi_5min',...
    'Pier_acc_gsd_Bi_5min',...
    'Pier_ait_N_Bi_5min',...
    'Pier_ait_diam_Bi_5min',...
    'Pier_ait_gsd_Bi_5min',...
    'Pier_DHM_Bi_5min',...
    'Pier_ss_N_Bi_retime_1hr',...
    'Pier_ss_diam_Bi_retime_1hr',...
    'Pier_ss_gsd_Bi_retime_1hr',...
    'Pier_acc_N_Bi_retime_1hr',...
    'Pier_acc_diam_Bi_retime_1hr',...
    'Pier_acc_gsd_Bi_retime_1hr',...
    'Pier_ait_N_Bi_retime_1hr',...
    'Pier_ait_diam_Bi_retime_1hr',...
    'Pier_ait_gsd_Bi_retime_1hr',...
    'Pier_DHM_Bi_retime_1hr',...
    'Pier_cluster_retime_1hr',...
    'Pier_ss_N_Bi_retime_30min',...
    'Pier_ss_diam_Bi_retime_30min',...
    'Pier_ss_gsd_Bi_retime_30min',...
    'Pier_acc_N_Bi_retime_30min',...
    'Pier_acc_diam_Bi_retime_30min',...
    'Pier_acc_gsd_Bi_retime_30min',...
    'Pier_ait_N_Bi_retime_30min',...
    'Pier_ait_diam_Bi_retime_30min',...
    'Pier_ait_gsd_Bi_retime_30min',...
    'Pier_DHM_Bi_retime_30min',...
    'Pier_cluster_retime_30min',...
    'Pier_ss_N_Bi_retime_2hr',...
    'Pier_ss_diam_Bi_retime_2hr',...
    'Pier_ss_gsd_Bi_retime_2hr',...
    'Pier_acc_N_Bi_retime_2hr',...
    'Pier_acc_diam_Bi_retime_2hr',...
    'Pier_acc_gsd_Bi_retime_2hr',...
    'Pier_ait_N_Bi_retime_2hr',...
    'Pier_ait_diam_Bi_retime_2hr',...
    'Pier_ait_gsd_Bi_retime_2hr',...
    'Pier_DHM_Bi_retime_2hr',...
    'Pier_cluster_retime_2hr',...
    'interpsonde_temp_retime_1hr',...
    'interpsonde_pres_retime_1hr',...
    'interpsonde_temp_retime_2hr',...
    'interpsonde_pres_retime_2hr',...
    'interpsonde_temp_retime_5min',...
    'interpsonde_pres_retime_5min',...
    'interpsonde_temp_retime_30min',...
    'interpsonde_pres_retime_30min',...
    'Pier_SMPS_PNSD_retime_1hr',...
    'Pier_SMPS_NSD_retime_1hr',...
    'Pier_SMPS_PNSD_retime_2hr',...
    'Pier_SMPS_NSD_retime_2hr',...
    'Pier_SMPS_PNSD_retime_5min',...
    'Pier_SMPS_NSD_retime_5min',...
    'Pier_SMPS_PNSD_retime_30min',...
    'Pier_SMPS_NSD_retime_30min',...
    'Pier_FittedNSD_Bi_retime_5min',...
    'Pier_NHM_Bi_retime_5min',...
    'Pier_FittedPNSD_Bi_retime_1hr',...
    'Pier_FittedNSD_Bi_retime_1hr',...
    'Pier_NHM_Bi_retime_1hr',...
    'Pier_FittedPNSD_Bi_retime_30min',...
    'Pier_FittedNSD_Bi_retime_30min',...
    'Pier_NHM_Bi_retime_30min',...
    'FM120_DSD_retime_5min',...
    'FM120_Nd_retime_5min',...
    'FM120_LWC_retime_5min',...
    'FM120_DSD_retime_1hr',...
    'FM120_Nd_retime_1hr',...
    'FM120_LWC_retime_1hr',...
    'FM120_DSD_retime_30min',...
    'FM120_Nd_retime_30min',...
    'FM120_LWC_retime_30min',...    
    'haze_class_5min',...
    'cloud_class_5min',...
    'FM120_DSD_cloud_5min',...
    'FM120_Nd_cloud_5min',...
    'FM120_LWC_cloud_5min',...
    'NDROP_Nd_cloud_5min',...
    'NDROP_LWP_cloud_5min',...
    'NDROP_tauc_cloud_5min',...
    'NDROP_CTH_cloud_5min',...
    'NDROP_CBH_cloud_5min',...
    'NDROP_cloud_dz_cloud_5min',...
    'Pier_SMPS_PNSD_cloud_5min',...
    'Pier_SMPS_NSD_cloud_5min',...
    'Pier_DHM_Bi_cloud_5min',...
    'Pier_NHM_Bi_cloud_5min',...
    'Pier_ss_N_Bi_cloud_5min',...
    'Pier_ss_diam_Bi_cloud_5min',...
    'Pier_ss_gsd_Bi_cloud_5min',...
    'Pier_acc_N_Bi_cloud_5min',...
    'Pier_acc_diam_Bi_cloud_5min',...
    'Pier_acc_gsd_Bi_cloud_5min',...
    'Pier_ait_N_Bi_cloud_5min',...
    'Pier_ait_diam_Bi_cloud_5min',...
    'Pier_ait_gsd_Bi_cloud_5min',...
    'interpsonde_temp_cloud_5min',...
    'interpsonde_pres_cloud_5min',...
    'Pier_NCCN_haze_1hr',...
    'FM120_DSD_haze_5min',...
    'FM120_Nd_haze_5min',...
    'FM120_LWC_haze_5min',...
    'NDROP_Nd_haze_5min',...
    'NDROP_LWP_haze_5min',...
    'NDROP_tauc_haze_5min',...
    'NDROP_CTH_haze_5min',...
    'NDROP_CBH_haze_5min',...
    'NDROP_cloud_dz_haze_5min',...
    'Pier_SMPS_PNSD_haze_5min',...
    'Pier_SMPS_NSD_haze_5min',...
    'Pier_kappa_haze_30min',...
    'Pier_DHM_Bi_haze_5min',...
    'Pier_NHM_Bi_haze_5min',...
    'Pier_ss_N_Bi_haze_5min',...
    'Pier_ss_diam_Bi_haze_5min',...
    'Pier_ss_gsd_Bi_haze_5min',...
    'Pier_acc_N_Bi_haze_5min',...
    'Pier_acc_diam_Bi_haze_5min',...
    'Pier_acc_gsd_Bi_haze_5min',...
    'Pier_ait_N_Bi_haze_5min',...
    'Pier_ait_diam_Bi_haze_5min',...
    'Pier_ait_gsd_Bi_haze_5min',...
    'interpsonde_temp_haze_5min',...
    'interpsonde_pres_haze_5min',...
    'DL_pier_cbh_haze_30min',...
    'DL_pier_cbw25_haze_30min',...
    'DL_pier_cbw50_haze_30min',...
    'DL_pier_cbw75_haze_30min',...
    'KAZR_Vd_haze_30min',...       
    'LowCloud_class_1hr',...
    'LowCloud_class_30min',...
    'LowCloud_class_5min',...
    'Pier_seff_CCN_NDROP_SoledadCloud_1hr',...
    'Pier_seff_NHM_CCN_SoledadCloud_1hr',...
    'DL_pier_sigma_w_SoledadCloud_haze_30min',...
    'DL_pier_wstar_SoledadCloud_haze_30min',...
    'DL_pier_sigma_w_SoledadCloud_cloud_30min',...
    'DL_pier_wstar_SoledadCloud_cloud_30min',...
    'DL_pier_sigma_w_SoledadCloud_30min',...
    'DL_pier_wstar_SoledadCloud_30min',...
    'Pier_smax_ARG00_sigma_w_SoledadCloud_30min',...
    'Pier_Nd_ARG00_sigma_w_SoledadCloud_30min',...
    'Pier_Dact_ARG00_sigma_w_SoledadCloud_30min',...
    'Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_30min',...
    'Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_30min',...
    'Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_30min',...
    'Pier_smax_ARG00_wstar_SoledadCloud_30min',...
    'Pier_Nd_ARG00_wstar_SoledadCloud_30min',...
    'Pier_Dact_ARG00_wstar_SoledadCloud_30min',...
    'Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_30min',...
    'Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_30min',...
    'Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_30min',...
    'Pier_Nd_ARG00_DL_SoledadCloud_30min',...
    'Pier_Dact_ARG00_DL_SoledadCloud_30min',...
    'Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_30min',...
    'Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_30min',...
    'Pier_smax_ARG00_sigma_w_SoledadCloud_1hr',... 
    'Pier_Nd_ARG00_sigma_w_SoledadCloud_1hr',... 
    'Pier_Dact_ARG00_sigma_w_SoledadCloud_1hr',...  
    'Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_1hr',... 
    'Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_1hr',... 
    'Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_1hr',...  
    'Pier_smax_ARG00_wstar_SoledadCloud_1hr',...  
    'Pier_Nd_ARG00_wstar_SoledadCloud_1hr',... 
    'Pier_Dact_ARG00_wstar_SoledadCloud_1hr',... 
    'Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_1hr',... 
    'Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_1hr',... 
    'Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_1hr',...  
    'Pier_Nd_ARG00_DL_SoledadCloud_1hr',...  
    'Pier_Dact_ARG00_DL_SoledadCloud_1hr',...  
    'Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_1hr',... 
    'Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_1hr',... 
    'Pier_smax_ARG00_sigma_w_SoledadCloud_2hr',... 
    'Pier_Nd_ARG00_sigma_w_SoledadCloud_2hr',...  
    'Pier_Dact_ARG00_sigma_w_SoledadCloud_2hr',... 
    'Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_2hr',...  
    'Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_2hr',... 
    'Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_2hr',...  
    'Pier_smax_ARG00_wstar_SoledadCloud_2hr',... 
    'Pier_Nd_ARG00_wstar_SoledadCloud_2hr',... 
    'Pier_Dact_ARG00_wstar_SoledadCloud_2hr',... 
    'Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_2hr',...  
    'Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_2hr',...  
    'Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_2hr',... 
    'Pier_Nd_ARG00_DL_SoledadCloud_2hr',... 
    'Pier_Dact_ARG00_DL_SoledadCloud_2hr',...  
    'Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_2hr',... 
    'Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_2hr',... 
    'Pier_smax_ARG00_sigma_w_SoledadCloud_stat',... 
    'Pier_Nd_ARG00_sigma_w_SoledadCloud_stat',... 
    'Pier_Dact_ARG00_sigma_w_SoledadCloud_stat',... 
    'Pier_smax_ARG00_AitAcc_sigma_w_SoledadCloud_stat',... 
    'Pier_Nd_ARG00_AitAcc_sigma_w_SoledadCloud_stat',... 
    'Pier_Dact_ARG00_AitAcc_sigma_w_SoledadCloud_stat',... 
    'Pier_smax_ARG00_wstar_SoledadCloud_stat',... 
    'Pier_Nd_ARG00_wstar_SoledadCloud_stat',... 
    'Pier_Dact_ARG00_wstar_SoledadCloud_stat',... 
    'Pier_smax_ARG00_AitAcc_wstar_SoledadCloud_stat',... 
    'Pier_Nd_ARG00_AitAcc_wstar_SoledadCloud_stat',... 
    'Pier_Dact_ARG00_AitAcc_wstar_SoledadCloud_stat',... 
    'Pier_Nd_ARG00_DL_SoledadCloud_stat',... 
    'Pier_Dact_ARG00_DL_SoledadCloud_stat',... 
    'Pier_Nd_ARG00_AitAcc_DL_SoledadCloud_stat',... 
    'Pier_Dact_ARG00_AitAcc_DL_SoledadCloud_stat',...
    'DL_pier_sigma_w_cloud',...
    'DL_pier_wstar_cloud',...
    'Pier_seff_CCN_FM120_SoledadCloud_1hr',...
    'Pier_seff_CCN_FM120_SoledadCloud_2hr',...
    'Pier_seff_CCN_FM120_SoledadCloud_stat',...
    'Pier_seff_CCN_NDROP_LowCloud_flag_count_1hr',...
    'Pier_seff_NHM_CCN_LowCloud_flag_count_1hr',...  
    'Pier_seff_DHM_kappa_LowCloud_flag_count_30min',...
    'Pier_seff_Wang25_LowCloud_flag_count_30min',...
    'Pier_smax_ARG00_DL_LowCloud_flag_count_30min',...                
    'Pier_smax_ARG00_AitAcc_DL_LowCloud_flag_count_30min',...        
    'Pier_smax_ARG00_KAZR_LowCloud_flag_count_30min',...                 
    'Pier_smax_ARG00_AitAcc_KAZR_LowCloud_flag_count_30min',...      
    'Pier_seff_CCN_NDROP_SoledadCloud_flag_count_1hr',...                              
    'Pier_seff_NHM_CCN_SoledadCloud_flag_count_1hr',...                  
    'Pier_seff_DHM_kappa_SoledadCloud_flag_count_30min',...                      
    'Pier_seff_Wang25_SoledadCloud_flag_count_30min',...                            
    'Pier_smax_ARG00_DL_SoledadCloud_flag_count_30min',...               
    'Pier_smax_ARG00_AitAcc_DL_SoledadCloud_flag_count_30min',...         
    'Pier_smax_ARG00_KAZR_SoledadCloud_flag_count_30min',...            
    'Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_flag_count_30min',...
    'Pier_seff_PSD_Nd_kappa_SoledadPreCloud_flag_count_5min',...         
    'Pier_seff_CCN_NDROP_SoledadPreCloud_flag_count_5min',...        
    'Pier_seff_CCN_FM120_SoledadCloud_flag_count_1hr',...
    'Pier_smax_ARG00_sigma_w_LowCloud_30min',...
    'Pier_smax_ARG00_AitAcc_sigma_w_LowCloud_30min',...
    'Pier_smax_ARG00_wstar_LowCloud_30min',...
    'Pier_smax_ARG00_AitAcc_wstar_LowCloud_30min',...
    'Pier_smax_ARG00_sigma_w_LowCloud_1hr',...
    'Pier_smax_ARG00_AitAcc_sigma_w_LowCloud_1hr',...
    'Pier_smax_ARG00_wstar_LowCloud_1hr',...
    'Pier_smax_ARG00_AitAcc_wstar_LowCloud_1hr',...
    'Pier_smax_ARG00_sigma_w_LowCloud_2hr',... 
    'Pier_smax_ARG00_AitAcc_sigma_w_LowCloud_2hr',...
    'Pier_smax_ARG00_wstar_LowCloud_2hr',... 
    'Pier_smax_ARG00_AitAcc_wstar_LowCloud_2hr',...
    'DL_pier_sigma_w_SoledadCloud_retime_1hr',...
    'DL_pier_wstar_SoledadCloud_retime_1hr',...
    'DL_pier_sigma_w_SoledadCloud_retime_2hr',...
    'DL_pier_wstar_SoledadCloud_retime_2hr',...
    'DL_pier_BelowCloud_TKE_mean_LowCloud_30min',...
    'DL_pier_sigma_w_LowCloud_30min',...
    'DL_pier_wstar_LowCloud_30min',...
    'DL_pier_BelowCloud_TKE_mean_LowCloud_retime_1hr',...
    'DL_pier_sigma_w_LowCloud_retime_1hr',...
    'DL_pier_wstar_LowCloud_retime_1hr',...
    'DL_pier_BelowCloud_TKE_mean_LowCloud_retime_2hr',...
    'DL_pier_sigma_w_LowCloud_retime_2hr',...
    'DL_pier_wstar_LowCloud_retime_2hr',...
    'Pier_seff_CCN_NDROP_LowCloud_flag_count_1hr',...
    'Pier_seff_NHM_CCN_LowCloud_flag_count_1hr',...                   
    'Pier_seff_DHM_kappa_LowCloud_flag_count_30min',...
    'Pier_seff_Wang25_LowCloud_flag_count_30min',...
    'Pier_smax_ARG00_DL_LowCloud_flag_count_30min',...                  
    'Pier_smax_ARG00_AitAcc_DL_LowCloud_flag_count_30min',...        
    'Pier_smax_ARG00_KAZR_LowCloud_flag_count_30min',...                 
    'Pier_smax_ARG00_AitAcc_KAZR_LowCloud_flag_count_30min',...      
    'Pier_seff_CCN_NDROP_SoledadCloud_flag_count_1hr',...                               
    'Pier_seff_NHM_CCN_SoledadCloud_flag_count_1hr',...                  
    'Pier_seff_DHM_kappa_SoledadCloud_flag_count_30min',...                        
    'Pier_seff_Wang25_SoledadCloud_flag_count_30min',...                            
    'Pier_smax_ARG00_DL_SoledadCloud_flag_count_30min',...               
    'Pier_smax_ARG00_AitAcc_DL_SoledadCloud_flag_count_30min',...           
    'Pier_smax_ARG00_KAZR_SoledadCloud_flag_count_30min',...             
    'Pier_smax_ARG00_AitAcc_KAZR_SoledadCloud_flag_count_30min',...     
    'Pier_seff_PSD_Nd_kappa_SoledadPreCloud_flag_count_5min',...        
    'Pier_seff_CCN_NDROP_SoledadPreCloud_flag_count_5min',...
    'Pier_seff_CCN_FM120_SoledadCloud_flag_count_1hr',...
    'Pier_smax_ARG00_sigma_w_flag_LowCloud_count_30min',...
    'Pier_smax_ARG00_AitAcc_sigma_w_flag_LowCloud_count_30min',...  
    'Pier_smax_ARG00_wstar_flag_LowCloud_count_30min',...
    'Pier_smax_ARG00_AitAcc_wstar_flag_LowCloud_count_30min',...
    'Pier_smax_ARG00_sigma_w_flag_SoledadCloud_count_30min',...
    'Pier_smax_ARG00_AitAcc_sigma_w_flag_SoledadCloud_count_30min',...
    'Pier_smax_ARG00_wstar_flag_SoledadCloud_count_30min',...
    'Pier_smax_ARG00_AitAcc_wstar_flag_SoledadCloud_count_30min',...
    'FM120_d_mid',...
    'EPCAPE_time_3hr',...
    'EPCAPE_time_datenum_3hr',...
    'Pier_ss_N_Bi_retime_3hr',...
    'Pier_ss_diam_Bi_retime_3hr',...
    'Pier_ss_gsd_Bi_retime_3hr',...
    'Pier_acc_N_Bi_retime_3hr',...
    'Pier_acc_diam_Bi_retime_3hr',...
    'Pier_acc_gsd_Bi_retime_3hr',...
    'Pier_ait_N_Bi_retime_3hr',...
    'Pier_ait_diam_Bi_retime_3hr',...
    'Pier_ait_gsd_Bi_retime_3hr',...
    'Pier_DHM_Bi_retime_3hr',...
    'Pier_cluster_retime_3hr',...
    'Pier_FittedPNSD_Bi_retime_2hr',...
    'Pier_FittedNSD_Bi_retime_2hr',...
    'Pier_NHM_Bi_retime_2hr',...
    'Pier_FittedPNSD_Bi_retime_3hr',...
    'Pier_FittedNSD_Bi_retime_3hr',...
    'Pier_NHM_Bi_retime_3hr',...
    'ARSCL_cloud_base_retime_1min',...
    'ARSCL_cloud_base_retime_10min',...
    'ARSCL_cloud_base_retime_1hr',...
    'ARSCL_cloud_base_retime_30min',...
    'ARSCL_cloud_base_retime_5min',...
    'ARSCL_cloud_base_retime_2hr',...
    'EIS_retime_1min',...
    'LCL_retime_1min',...
    'LTS_retime_1min',...
    'interpsonde_height',...
    'Pier_CCN_corrected_retime_1hr',...
    'Pier_kappa_retime_1hr',...
    'Pier_CCN_corrected_retime_2hr',...
    'Pier_kappa_retime_2hr',...
    'Soledad_kappa_retime_10min',...
    'Soledad_kappa_retime_15min',...
    'Soledad_kappa_retime_30min',...
    'Soledad_kappa_retime_1hr',...
    'Soledad_kappa_retime_2hr',...
    'Pier_CCN_corrected_30min',...
    'Pier_kappa_30min',...
    'Soledad_kappa_5min')




