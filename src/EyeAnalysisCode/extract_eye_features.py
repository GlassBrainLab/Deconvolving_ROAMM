# UVM Glass Brain
# May 2022
# George Spearing

# Main file to run analysis on reading experiment.

# Created 05/2022 by George Spearing 
# Updated 10/31/2023 by HS
# Updated 11/3/2023 by HS - add function documentations
#                         - create a new repo for Mindless Reading analyses
# Updated 11/10/23 by HS - add group extraction
# Updated 11/24/23 by HS - match nearby words (index off by 1) to clicked words
#                        - use page end time for valid onset but unfound offset
# Updated 01/19/24 by HS - add another two types of analyses of eye features
#                        - pack repeated code into functions
# Updated 4/9/24 by HS - estimate MR on/offset by finding the maximum subarray
#                        see convert_click_to_time func for more details

# TODO: ParseEyeLinkAsc cannot handle multiple calibrations in the same session. Please fix
# %% Packages
import argparse
import os
import glob
import re
import copy
import numpy as np
import pandas as pd                         # for saving data files
import reading_analysis as ra               # for all extra functions
import psychopy_analysis as pa              # for matching clicks
import plot_reading as pr                   # for plotting


# %% Constants and Functions

# location where the reading images and coordinate files are located
READING_DIR = '../../MindlessReading/Reading' # hardcoded. folder, relative to THIS file location


def extract_group_features(path='../../../Data/', mono_dataset=[]):
    '''
    This function finds all individual subject folder and call function to them
    to extract eye features. 

    Parameters
    ----------
    path : srtring, optional
        DESCRIPTION. The relative path of data collection folder
        The default is '../../../Data/'.
    mono_dataset : string list, optional
        DESCRIPTION. Contains information about the mono dataset
        For example, if s10001 was recorded using mono mode, mono_dataset=[10001]
        The default is [].

    Returns
    -------
    None.

    '''
    # get all subject folders in the root path
    subject_folders = glob.glob(f'{path}s[0-9]*')
    # loop through individual subject
    for subject_folder in subject_folders:
        # extract subject ID
        sub_id = re.findall(r's\d+', subject_folder)[0]
        # get the last five digit ID
        sub_id = int(sub_id[-5:])
        # check for mono mode
        if sub_id in mono_dataset:
            extract_subject_eye_features(sub_id, mode='mono')
        else:
            extract_subject_eye_features(sub_id)
            

def extract_subject_eye_features(subject, mode='bino', tau=0):
    '''
    This function serves as a wrapper that calls other function to parse and 
    analyze eye features, 

    Parameters
    ----------
    subject : TYPE
        DESCRIPTION.
    mode : TYPE, optional
        DESCRIPTION. The default is 'bino'.
    tau : TYPE, optional
        DESCRIPTION. The default is 0.

    Raises
    ------
    Exception
        DESCRIPTION. If no PsychoPy file matches eye-tracking file, i.e. run 
        numbers are not matched
                                                                
    Returns
    -------
    None. Subject eye features (L&R or mono) will be saved as csv file(s)

    '''
    # print beginning sentence
    print(f'\nBegin to Extract Eye Features for Subject {subject}...')
    # declare the path to the subject data folder
    dir_prefix = f'../../../Data/s{subject}'
    
    # eye tracking data folder
    dir_eye = f'{dir_prefix}/eye'
    # PsychoPy log files folder
    dir_log = f'{dir_prefix}/log'
    # extract all eye tracking files and sort based on run
    eye_files = np.sort(os.listdir(dir_eye))
    # extract all PsychoPy behavrioal files and sort based on run
    beh_files = np.sort(os.listdir(dir_log))
    
    # create empty dataframe to store pupil epochs
    df_pupil = pd.DataFrame()
  
    # for binocular recording type, we separate data into left and right eye
    if mode == 'bino':
        eye_type = ['L', 'R']
        df_list_whole = [pd.DataFrame(), pd.DataFrame()]
        df_list_same = [pd.DataFrame(), pd.DataFrame()]
        df_list_last = [pd.DataFrame(), pd.DataFrame()]
    else:
        eye_type = [mode]
        df_list_whole = [pd.DataFrame()]
        df_list_same = [pd.DataFrame()]
        df_list_last = [pd.DataFrame()]
        
    for eye_file in eye_files:
        # extract run index from eye file
        eye_index = extract_run_index(eye_file, '.asc')
        if eye_index < 0:
            continue
        else:
            # boolean variable to make sure every eye file matches to a psychopy file
            is_match = False
            for beh_file in beh_files:
                # extract run index from PsychoPy .csv file
                beh_index = extract_run_index(beh_file, '.csv')
                # for the same run/session number
                if eye_index == beh_index:
                    is_match = True
                    print(f'\n============================ Run{eye_index} Log ==============================')
                    print(f'Eye-Tracking File Name: {eye_file}')
                    print(f'PsychoPy File Name: {beh_file}')
                    current_df_dict, cur_df_pupil = parse_eye_single_run(dir_eye, eye_file, 
                                                                         f'{dir_log}/{beh_file}', 
                                                                         mode, eye_index, tau)
                    # horizontally append pupil epochs into the dataframe
                    df_pupil = pd.concat([df_pupil, cur_df_pupil], axis=1)
                    
                    # get eye features from the dict
                    current_df_whole = current_df_dict['whole']
                    current_df_same = current_df_dict['same']
                    current_df_last = current_df_dict['last']
                    # append L/R/mono dataframe separately
                    for df_index in range(len(eye_type)):
                        df_list_whole[df_index] = pd.concat([df_list_whole[df_index],
                                                             current_df_whole[df_index]])
                        df_list_same[df_index] = pd.concat([df_list_same[df_index],
                                                             current_df_same[df_index]])
                        df_list_last[df_index] = pd.concat([df_list_last[df_index],
                                                             current_df_last[df_index]])
                    break
            # raise an exception if no PsychoPy file matches eye-tracking file
            if not is_match:
                raise Exception(f'Eye file: {eye_file} has no matched PsychoPy file!')
    
    # save L/R/bino dataframe separately
    for df_index in range(len(eye_type)):
        eye = eye_type[df_index]
        # save features into a csv file
        print(f'Save Data for {eye} eye...')
        # calculate normalized pupil size for three dataframes
        df = df_list_whole[df_index]
        df['norm_pupil_size'] = df['mean_pupil_size']/np.mean(df['mean_pupil_size'])
        df.to_csv(dir_prefix + f'/s{subject}_{eye}_features_whole.csv')
        
        df = df_list_same[df_index]
        df['norm_pupil_size'] = df['mean_pupil_size']/np.mean(df['mean_pupil_size'])
        df.to_csv(dir_prefix + f'/s{subject}_{eye}_features_same.csv')
        
        df = df_list_last[df_index]
        df['norm_pupil_size'] = df['mean_pupil_size']/np.mean(df['mean_pupil_size'])
        df.to_csv(dir_prefix + f'/s{subject}_{eye}_features_last.csv')
    
    df_pupil.to_csv(dir_prefix + f'/s{subject}_PupilTrace.csv')
    
    # print finish sentence
    print('================================= Log =================================')
    print(f'Subject: {subject} has been DONE!\n')
    
def extract_run_index(file_name, file_type, re_pattern=r'r[0-9]'):
    '''
    This funciton uses regular experssion to extract run/session index number

    Parameters
    ----------
    file_name : string
        DESCRIPTION. file name
    file_type : string
        DESCRIPTION. file type 
            .asc for eye tracking data
            .csv for PsychoPy file
    re_pattern : string
        DESCRIPTION. The pattern for run/session index number
        Default: *_r[0-9]_*

    Returns
    -------
    run_index : int
        DESCRIPTION. the run/session index number extracted from input file

    '''
    # check whether the file name ends with specified file type
    if (file_name.endswith(file_type)):
        # use the regular pattern to extract the run/session index number
        run_index = re.search(re_pattern, file_name, re.IGNORECASE)
        run_index = int(run_index[0][-1])
    
    # if not meets the file type, return -1 for the run_index
    else:
        run_index = -1
    
    return run_index


def parse_eye_single_run(fileDir, fileName, beh_file_path, 
                         mode, run, tau, dataPlot=True):
    '''
    main body to control parsing and feature extraction
    The variables here come from the argParse located at the end of this file. 

    input:  fileDir - directory where the .asc files live
            fileName - filename for the .asc file
            dataPlot - type of plot to display once features are extracted
    output: None, shows plots if user selected
    '''
    
    reading_convert = {'history_of_film':'History of Film',
                       'pluto':'Pluto',
                       'serena_williams':'Serena Williams',
                       'the_voynich_manuscript':'The Voynich Manuscript',
                       'prisoners_dilemma':'Prisoners Dilemma'}
    

    # get the data in pandas dataframe
    dfTrial,dfMsg,dfFix,dfSacc,dfBlink,dfSamples = ra.get_data(fileName, fileDir)

    # for binocular recording type, we separate data into left and right eye
    if mode == 'bino':
        eye_type = ['L', 'R']
    else:
        eye_type = [mode]
    
    # declare dict to store eye features and convert to df later
    # use deepcopy for each type of analyses
    eye_feature_dict = {'run':[], 'reading': [], 'page_num': [], 
                        'num_blinks': [], 'num_fixations': [], 
                        'num_saccades': [],'norm_blink_freq': [], 
                        'pupil_slope': [], 'mean_pupil_size': [], 
                        'mean_blink_duration': [], 'norm_pupil_size':[],
                        'norm_num_word_fix': [], 'norm_saccade_count': [], 
                        'norm_in_word_regression': [], 'norm_out_word_regression': [], 
                        'zipf_duration_correlation': [], 'norm_total_viewing':[],
                        'word_length_duration_correlation': [],
                        'reported_MW':[], 'valid_MW':[], 'win_start': [], 
                        'win_end': [], 'task_start':[], 'page_start':[],
                        'page_end':[], 'win_duration':[], 'win_type': []}
    # declare empty list to store parsed dataframe(s)
    df_list = {'whole':[], 'same':[], 'last':[]}
    
    # create zipf dict
    zipf_dict = ra.create_zipf_dict()
    
    # declare empty dataframe to store pupil epochs
    df_pupil = pd.DataFrame()
    
    for eye in eye_type:
        # parse out page timestamps
        pages = ra.page_timestamp(dfMsg, tau) # returns a list of page objects
        
        # sort data frames by page
        ra.sort_times(dfBlink, dfFix, dfSacc, dfSamples, pages, eye)
        
        # parse out the csv file of the reading
        for page in pages:
            ra.words_of_pages(READING_DIR, page, zipf_dict)
        
        #======================== Data Analysis ===============================
        print(f'Analyzing and Calculating Data for {eye} eye...')
        # deepcopy eye_feature_dict
        eye_feature_dict_whole = copy.deepcopy(eye_feature_dict)
        eye_feature_dict_same = copy.deepcopy(eye_feature_dict)
        eye_feature_dict_last = copy.deepcopy(eye_feature_dict)
        
        # get words matched to clicks
        matched_words = pa.match_clicks_to_words(beh_file_path)
        
        # create specific folder for each eye (or mono) for each analysis type
        if dataPlot:
            print(f'Plotting Eye Features for {eye} eye...')
            # whole time window
            out_whole_dir = fileDir + '/../plots/whole/' + f'{eye}/run-{run}/'
            os.makedirs(out_whole_dir, exist_ok=True)
            # same time window
            out_same_dir = fileDir + '/../plots/same/' + f'{eye}/run-{run}/'
            os.makedirs(out_same_dir, exist_ok=True)
            # time window for last a few seconds
            out_last_dir = fileDir + '/../plots/last/' + f'{eye}/run-{run}/'
            os.makedirs(out_last_dir, exist_ok=True)

        # for each page, claculate some features
        for page_index, page in enumerate(pages):
            # store features only for the 1st pass pages
            if(page.page_view=='1st Pass'):
                
                # match the fixation to the actual words on that page
                page.fixation_match()            
                # convert clicks into time values
                page_num = page.page_number
                
                # for any reported page
                if type(matched_words['first_word'].iloc[page_num]) == str:
                    # call function to match 
                    convert_click_to_time(page, matched_words)
                
                # run analyses over the whole time period
                page_whole = copy.deepcopy(page)
                extract_feature_whole(eye_feature_dict_whole, page_whole, 
                                      run, reading_convert)
                
                # run analyses over the same time period
                page_same = copy.deepcopy(page)
                extract_feature_same(eye_feature_dict_same, page_same,
                                     run, reading_convert)
                # run analyses over the last a few seconds on the page
                page_last = copy.deepcopy(page)
                extract_feature_last(eye_feature_dict_last, page_last,
                                     run, reading_convert)
                
                # for those MW window longer than 6 seconds
                if page_whole.mw_offset-page_whole.mw_onset >= 6:
                    # for those MW onset at least 6 sec later than the page starting time
                    if page_whole.mw_onset-page_whole.time_start > 6:
                        print(f'Extract Pupil Epochs from {eye} eye on page {page_index}...')
                        # save pupil trace data 6s after the onset and before the offset
                        on_array, off_array, ctr_array = extract_pupil_trace(page_whole)
                        page_num = page_whole.page_number
                        df_pupil[f'{eye}_r{run}_page{page_num}_onset'] = on_array
                        df_pupil[f'{eye}_r{run}_page{page_num}_offset'] = off_array
                        df_pupil[f'{eye}_r{run}_page{page_num}_control'] = ctr_array
                        
                
                #====================== Feature Plotting ======================
                if dataPlot:
                    pr.plot_save_image(out_whole_dir, page_whole, eye, 
                                       run, win_type='whole')
                    pr.plot_save_image(out_same_dir, page_same, eye, 
                                       run, win_type='same')
                    pr.plot_save_image(out_last_dir, page_last, eye, 
                                       run, win_type='last')
        
        # save to dataframe
        df_whole = pd.DataFrame(data=eye_feature_dict_whole)
        df_same = pd.DataFrame(data=eye_feature_dict_same)
        df_last = pd.DataFrame(data=eye_feature_dict_last)
        df_list['whole'].append(df_whole)
        df_list['same'].append(df_same)
        df_list['last'].append(df_last)

    # return the results
    return df_list, df_pupil

def save_page_data_to_dict(eye_dict, page, run, reading_convert, win_type):
    '''
    This is a helper function to call analyses funcs and save eye features 
    in page object to a dict. 

    Parameters
    ----------
    eye_dict : dict
        DESCRIPTION. a reference of eye_feature_dict, which is a dict of eye
            features and sample labels that are saved in the .csv file. 
    page : object
        DESCRIPTION. See page.py for more details. 
    run : int
        DESCRIPTION. the run/session index number extracted from input file
    reading_convert : dict
        DESCRIPTION. a dict of reading names.
    win_type : str or np.nan
        DESCRIPTION. a sample label

    Returns
    -------
    None. But the input eye_dict gets modified so that it stores the 
    information of the current page object

    '''
    
    # calculate eye features
    page.calculate_features()
    if page.num_fixations > 0:
        page.regressions_in_word()
        page.normalize_data()
    
    # add data to table (this is a dict that will be saved as a csv)
    eye_dict['run'].append(run)
    eye_dict['reading'].append(reading_convert[page.reading])
    eye_dict['page_num'].append(page.page_number) 
    eye_dict['num_blinks'].append(page.num_blinks) 
    eye_dict['num_fixations'].append(page.num_fixations)
    eye_dict['num_saccades'].append(page.num_saccades)
    eye_dict['mean_pupil_size'].append(page.pupil_mean)
    eye_dict['norm_pupil_size'].append(np.nan)
    eye_dict['pupil_slope'].append(page.pupil_slope)
    eye_dict['mean_blink_duration'].append(page.mean_blink_duration)
    eye_dict['norm_blink_freq'].append(page.norm_blink_freq)
    eye_dict['norm_num_word_fix'].append(page.norm_num_word_fix)
    eye_dict['norm_saccade_count'].append(page.norm_saccade_count)
    eye_dict['norm_in_word_regression'].append(page.norm_in_word_regression)
    eye_dict['norm_out_word_regression'].append(page.norm_out_word_regression)
    eye_dict['zipf_duration_correlation'].append(page.zipf_duration_correlation)
    eye_dict['word_length_duration_correlation'].append(page.word_length_duration_correlation)
    eye_dict['norm_total_viewing'].append(page.norm_total_viewing)
    eye_dict['reported_MW'].append(int(page.mw_reported))
    eye_dict['valid_MW'].append(int(page.valid_mw))
    eye_dict['task_start'].append(page.task_start)
    eye_dict['win_start'].append(page.mw_onset)
    eye_dict['win_end'].append(page.mw_offset)
    eye_dict['win_duration'].append(page.duration)
    eye_dict['win_type'].append(win_type)
    eye_dict['page_start'].append(page.time_start)
    eye_dict['page_end'].append(page.time_end)


def extract_feature_whole(eye_feature_dict_whole, page, run, reading_convert):
    '''
    This function saves analyzed eye features over the whole period into the 
    dict. For normal reading sample, the time window is the whole reading page.
    For mindless reading sample, the time window is the whole reported MW 
    window. Note that reported but invalid (i.e. duration < 5s) samples do not
    get assigned win_type (i.e. win_type = np.nan).
    
     ________________________
    |_______NR sample_______|
     ________________________  ________________
    |_______________________|||___MR sample___|
                             |
                           mw onset

    Parameters
    ----------
    eye_feature_dict_whole : dict
        DESCRIPTION. a reference of a deepcopy of eye_feature_dict, which is 
        a dict of eye features and sample labels that are saved in the .csv file. 
    page : object
        DESCRIPTION. See page.py for more details. 
    run : int
        DESCRIPTION. the run/session index number extracted from input file
    reading_convert : dict
        DESCRIPTION. a dict of reading names.

    Returns
    -------
    None. But the eye_feature_dict_whole dict gets modified so that it stores
    the informatino of the current page object

    '''
    # assign win_type to the current sample
    # NR: normal reading; no reported MW
    # MR: mindless reading; reported MW and valid MW
    # nan: reported MR but invalid MW
    if page.mw_reported:
        page.win_type = -1
        if page.valid_mw:
            win_type = 'MR'
        else:
            win_type = np.nan
    else:
        win_type = 'NR'
    
    # add data to table (this is a dict that will be saved as a csv)
    save_page_data_to_dict(eye_feature_dict_whole, page, run, 
                           reading_convert, win_type)
    

def extract_feature_same(eye_feature_dict_same, page, run, reading_convert, 
                         time_offset=2):
    '''
    This function saves analyzed eye features over the same period into the 
    dict. For normal reading sample, the time window is just before the 
    reported mind-wandering onset. For mindless reading sample, the time 
    window is the normal reported MW window. NR and MR are modifeid so that
    they have the same duration. Note that normal reading page and reported but 
    invalid (i.e. duration < 5s) samples do not get assigned win_type 
    (i.e. win_type = np.nan).
     ________________                                ________________
    |___NR sample___|__time offset__|__time offset__|___MR sample___|
                                    |
                                 mw onset

    Parameters
    ----------
    eye_feature_dict_same : dict
        DESCRIPTION. a reference of a deepcopy of eye_feature_dict, which is 
        a dict of eye features and sample labels that are saved in the .csv file. 
    page : object
        DESCRIPTION. See page.py for more details. 
    run : int
        DESCRIPTION. the run/session index number extracted from input file
    reading_convert : dict
        DESCRIPTION. a dict of reading names.
    time_offset : int, optional
        DESCRIPTION. the offset between NR and MR time windows in seconds. 
            The default is 2.

    Returns
    -------
    None. But the eye_feature_dict_same dict gets modified so that it stores
    the informatino of the current page object

    '''
    # for page with valid reported MW
    if page.valid_mw:
        # create sample for mindless reading
        win_type = 'MR'
        page.win_type = -1
        # subtract time_offset from the onset of MW
        page.mw_onset += time_offset
        # if NR time window is shorter than MR
        # truncate the MR window time to keep them the same duration
        MR_duration = page.mw_offset-page.mw_onset
        NR_duration = page.mw_onset-page.time_start-time_offset*2
        if MR_duration > NR_duration:
            page.mw_offset = page.mw_onset + NR_duration
        # add data to table (this is a dict that will be saved as a csv)
        save_page_data_to_dict(eye_feature_dict_same, page, run, 
                               reading_convert, win_type)
          
        # create sample for normal reading with the same duration
        win_type = 'NR'
        page.win_type = 1
        page.mw_offset = page.mw_onset-time_offset*2
        page.mw_onset = np.max((page.time_start,
                                (page.mw_offset-MR_duration)))
        # add data to table (this is a dict that will be saved as a csv)
        save_page_data_to_dict(eye_feature_dict_same, page, run, 
                               reading_convert, win_type)
    
    # for page without valid reported MW
    else:
        win_type = np.nan
        # add data to table (this is a dict that will be saved as a csv)
        save_page_data_to_dict(eye_feature_dict_same, page, run, 
                               reading_convert, win_type)


def extract_feature_last(eye_feature_dict_last, page, run, reading_convert, 
                         win_duration=5):
    '''
    This function saves analyzed eye features over the last a few seconds on 
    the page into the dict for both normal and mindless reading. Note that 
    reported but invalid (i.e. duration < 5s) samples do not get assigned 
    win_type (i.e. win_type = np.nan).
    
    dur(NR) = dur(MR) = win_duration
     ________________                                
    |___NR sample___|__|
                       |
                page end time
     ________________                                
    |___MR sample___|__|
                       |
                page end time           

    Parameters
    ----------
    eye_feature_dict_last : dict
        DESCRIPTION. a reference of a deepcopy of eye_feature_dict, which is 
        a dict of eye features and sample labels that are saved in the .csv file. 
    page : object
        DESCRIPTION. See page.py for more details. 
    run : int
        DESCRIPTION. the run/session index number extracted from input file
    reading_convert : dict
        DESCRIPTION. a dict of reading names.
    win_duration : int, optional
        DESCRIPTION. the duration of sample time window in seconds. 
            The default is 5.

    Returns
    -------
    None. But the eye_feature_dict_last dict gets modified so that it stores
    the informatino of the current page object

    '''
    # declare time offset to account for gaze not on the monitor
    time_offset = 1
    
    # assign win_type to the current sample
    # NR: normal reading; no reported MW
    # MR: mindless reading; reported MW and valid MW
    # nan: reported MR but invalid MW
    if page.mw_reported:
        win_type = 'MR'
        page.win_type = -1
    else:
        win_type = 'NR'
        # set bool to be true so that eye features will be extracted only from
        # defined time window (i.e. last a few seconds on the page)
        page.mw_reported = True
        page.valid_mw = True
        
    # create sample over last several seconds on the current page
    page.mw_offset = page.time_end - time_offset
    page.mw_onset = page.mw_offset - win_duration
        
    # add data to table (this is a dict that will be saved as a csv)
    save_page_data_to_dict(eye_feature_dict_last, page, run, 
                           reading_convert, win_type)


def convert_click_to_time(page, matched_words):
    '''
    This function finds time values for clicked words by looking at the first
    and the last fixation between two clicked words using Kadane's algorithm.
    
        Each fixation out of the MR window gets assigned a negative value (-1), 
        while fixation in the window gets assigned a positive value (+1.5). The
        function then finds the maximum subarray from this fixation value array.
        Time values for the first and the last fixation are then used as MR
        onset and offset. 

    Parameters
    ----------
    page : object reference
        DESCRIPTION. See page.py file for more details.
    matched_words : list of list (tuple)
        DESCRIPTION. len(matched_words) matches number of reported MW in csv file
        For each report, two words matched to two clicks are returned. 

    Returns
    -------
    None. But since page object is passed as a reference, fileds about the MW
    onset and offset will get modified after the function call 

    '''
    
    # get the page number
    page_num = page.page_number
    # set the mw_reported field to True
    page.mw_reported = True
    
    # get the index of word matched to click
    click1_word_index = matched_words['first_index'].iloc[page_num]
    click2_word_index = matched_words['second_index'].iloc[page_num]
    # make sure they are in order
    if click1_word_index > click2_word_index:
        click1_word_index, click2_word_index = click2_word_index, click1_word_index
    # update the clicked word (is_error = 1)
    page.true_words.at[click1_word_index, 'is_error'] = 1
    page.true_words.at[click2_word_index, 'is_error'] = 1
    
    # get indices of fixations between two reported words
    fix_mask = (page.fixations['fixed_word_index'] >= click1_word_index) & \
               (page.fixations['fixed_word_index'] <= click2_word_index)
    
    if np.sum(fix_mask) > 0:
        # convert it into int arrays:
        # -1: fixation out of the MR window
        # 1: fixation in the window
        fix_array = [1.5 if mw_fix else -1 for mw_fix in fix_mask]
        
        # declare variables to store information
        max_fix = float('-inf')
        current_fix = 0
        reset = True
        onset_ind = -1
        offset_ind = -1
        ind_dict = {'onset':-1, 'offset':-1}
        # use Kadane's algorithm to find the subarray containing maximum 
        # fixations in mind-wandering window
        for ind, fix_val in enumerate(fix_array):
            if reset:
                onset_ind = ind
            current_fix += fix_val
            
            if current_fix >= max_fix:
                max_fix = current_fix
                offset_ind = ind
                ind_dict['onset'] = onset_ind
                ind_dict['offset'] = offset_ind
            
            if current_fix < 0:
                current_fix = 0
                reset = True
            else:
                reset = False
        
        # onset
        # if the first word is selected, use the first fixations as onset
        if click1_word_index == 0:
            onset_ind = 0
        else:
            onset_ind = ind_dict['onset']
        tStart = page.fixations['tStart'].iloc[onset_ind]
        page.mw_onset = tStart/1000
        
        # offset
        offset_ind = ind_dict['offset']
        tStart = page.fixations['tStart'].iloc[offset_ind]
        page.mw_offset = tStart/1000
    
    # check for valid mind-wandering onset and offset for the current page object
    if page.mw_onset > 0 and (page.mw_offset-page.mw_onset) > 5:
        page.valid_mw = True
                

def extract_pupil_trace(page, duration=6):
    '''
    This function takes page object and extract pupil samples for a total
    duration of 6 seconds for three different types:
        onset: MW onset ---------6s--------->
        offset: <---------6s--------- MW offset
        control (ctr): <---------6s--------- MW onset
    Pupil samples are nomalized by subtracting average pupil size of piror MW
    period (i.e. page start time -------> MW onset)

    Parameters
    ----------
    page : Tobject
        DESCRIPTION. See page.py for more details. 
    duration : int, optional
        DESCRIPTION. The duration of pupil trace window. 
            The default is 6.
            Ref: https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0226792

    Returns
    -------
    onset_array : numpy float array, len = duration x sampling fs
        DESCRIPTION.
    offset_array : numpy float array, len = duration x sampling fs
        DESCRIPTION.
    ctr_array : numpy float array, len = duration x sampling fs
        DESCRIPTION.

    '''
    # define the sampling frequency for sample data
    # original 1000 Hz, but resampled to 100 Hz
    fs = 100
    # define the duration in sample count
    epoch_dur = fs * duration
    
    # get the sample dataframe
    df = page.pupils
    pupils = np.array(df['pupil'])
    time = df['tSample']
    
    # find the index for onset pupil trace 
    ind = np.argmin(np.abs(time-page.mw_onset*1000))
    # compute the baseline
    baseline = np.mean(pupils[0:ind])
    # extract the pupil trace into an array
    onset_array = np.array(pupils[ind:ind+epoch_dur]-baseline)
    
    # extract pupil trace before the onset as the control group
    ctr_array = np.array(pupils[ind-epoch_dur:ind]-baseline)
    
    # find the index for offset pupil trace 
    ind = np.argmin(np.abs(time-page.mw_offset*1000))
    # extract the pupil trace into an array
    offset_array = np.array(pupils[ind-epoch_dur:ind]-baseline)
            
    # return pupil epochs
    return onset_array, offset_array, ctr_array
    



# %% Call function     

# run eye-tracking analysis on single subject s10111
#extract_subject_eye_features(10111)

# run group eye-tracking analysis 
# note that s10093 has monocular dataset
#extract_group_features(mono_dataset=[10093])





