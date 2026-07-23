# class representation of a single page and all the details of that page

# Created 05/22 by GS
# Updated 10/10/23 by HS - turn true_words and fixations into pd dataframe
#                         - simplify fixation match
# Updated 11/1/23 by HS - fix the bug related df when matching fixation to word
# Updated 11/9/23 by HS - add 'zipf' to self.fixations for direct zipf-duration
#                         calculation 
#                       - new fileds to store information about reported MW
#                       - new function to extract self.feature_data only from
#                         reported mind-wandering time window
# updated 2/13/24 by HS - store blinks, fixatoins, and saccades info directly
#                         into dataframe instead of dict 
# updated 2/19/24 by HS - use samples for pupil size info

import numpy as np
import re
import pandas as pd
import reading_analysis as ra

class Page():

    def __init__ (self, start_time, imageLocation, page_view):
        
        # timestamp when the task starts
        self.task_start = 0
        # is MW reported. By default it is false
        self.mw_reported = False
        # is reported MW window valid (duration > 5 seconds)
        self.valid_mw = False
        # reported mind-wandering onset and offset
        self.mw_onset = np.nan
        self.mw_offset = np.nan
        
        # win_type to inform the type of window (MR/NR/np.nan) to extract eye
        # features
        # -1: MR
        # 0 : out of time window
        # 1 : NR
        self.win_type = 1
        
        # image file location saved locally
        self.image_file_location = imageLocation # page folder and title information
        # self.image_ = imageLocation.split('/')[0] # reading choice=[mismeasure_man, soap_bubbles, gambled_away]
        self.page_view = page_view # '1st Pass' or 'Select Error' or '2nd Pass'

        self.page_number = 0 # parsed from file lcoation infromation. page number that is being viewed on image
        self.time_start = start_time
        self.time_end = 0
        self.duration = 0
        # self.is_error_page = False
        self.error_type = 'Control' # parsed from file location information
        self.in_word_regression = []
        self.out_word_regression = []

        # actual words displayed on the image page
        # dataframe adapted from reading coordinate file
        # Columns: 
        # words, width, height, center_x, center_y, is_error, ...
        # word_fix_times, fix_duration, sensetivity, zipf (in eyelink pixels)
        self.true_words = None
        
        # dataframe adapted from saved fixation csv file
        # Columns: 
        # tStart, tEnd (miliseconds), duration, xAvg, yAvg, pupilAvg, fixed_word, fixed_word_index, zipf
        self.fixations = None 
        
        # dataframe adapted from saved blink csv file
        # Columns: 
        # tStart, tEnd (miliseconds), duration
        self.blinks = None
        
        # dataframe adapted from saved saccade csv file
        # Columns: 
        # tStart, tEnd (miliseconds), duration, xStart, yStart, 
        # xEnd, yEnd, ampDeg, vPeak
        self.saccades = None
        
        # dataframe adapted from saved sample csv file
        # Columns: 
        # tSample, X, Y, Pupil
        self.pupils = None

        self.pupil_slope = 0
        self.num_blinks = 0
        self.mean_blink_duration = np.nan
        self.num_saccades = 0
        self.num_fixations = 0
        
        self.norm_blink_freq = np.nan
        self.norm_num_word_fix = np.nan
        self.norm_saccade_count = np.nan
        self.norm_in_word_regression = np.nan
        self.norm_out_word_regression = np.nan
        self.norm_total_viewing = np.nan
        self.word_length_duration_correlation = np.nan
        self.zipf_duration_correlation = np.nan

        self.parse_file_location(imageLocation)
        

    def parse_file_location(self, imageLocation):

        # 02/22/23 Example imageLocation format: 
        # the_voynich_manuscript/the_voynich_manuscript_control/
        # the_voynich_manuscript_control_page01.png
        locationValues = imageLocation.split('/') 
        
        # extract reading article
        self.reading = locationValues[0]
        
        # use regular expression to extract page number
        self.page_number = int(re.findall(r"[-+]?(?:\d*\.\d+|\d+)", imageLocation)[-1])

        # from the image folder extract the error_type
        # ex. locationValues[1] = 'the_voynich_manuscript_control' --> error_type = 'control'
        self.error_type = locationValues[1].split('_')[-1]


    def calculate_duration(self):
        self.duration = self.time_end - self.time_start # all times in seconds
        

    def convert_pixel_to_eyelink(self,x_image,y_image):
        """
        converts image pixels  to eyelink pixels

        inputs:

        x_image: float
        The term to convert x coordinates to eye link

        y_image: float
        The term to convert y coordinates to eyelink
    ​
        output:

        x_eyelink : float
        the converted x coordinate

        y_eyelink: float
        the converted y coordinate

        (Assuming we are converting from the dimensions 1209x918 to 1418x1070)(x,y)
        """

        #changes x to eyelink coordinates
        # x_eyelink = (1418/1209)*x_image+355.2
        x_eyelink = (1080 * 1.3/1900)*x_image+258

        #changes y to eyelink coordinates
        # y_eyelink = (1070/918)*y_image+27
        y_eyelink = (1080 * 0.99/1442)*y_image+5.4

        return x_eyelink,y_eyelink


    def convert_eyelink_to_image_pixel(self, x_eyelink, y_eyelink):
        '''
        Convert eyeylink coords to pixel for image (1900 x 1442 pixels) 
        displayed at pos (0, 0) w/ size (1.3, 0.99) in PsychoPy.

        Parameters
        ----------
        x_eyelink : float
            DESCRIPTION. eyelink coord unit
        y_eyelink : float
            DESCRIPTION. eyelink coord unit
        
        Returns
        -------
        x_pixel : float
            DESCRIPTION. Image pixel unit
        y_pixel : float 
            DESCRIPTION. Image pixel unit 

        '''
        x_pixel = (x_eyelink-258) * 1900 / (1080*1.3)
        y_pixel = (y_eyelink-5.4) * 1442 / (1080*0.99)
        return x_pixel, y_pixel
    
    
    def fixation_match(self):
        '''
        match the fixation to the true word in the list of words.

        intput: self - allows access to the variables
        output: None, does change the following object variables:
                self.fixations - the fixations in the page
                self.true_words - the actual word and the information about that word

        '''
        
        # declare three new columns and assign default values
        self.fixations['fixed_word'] = 'NOT_FOUND'
        self.fixations['fixed_word_index'] = float('inf')
        self.fixations['zipf'] = 0
        self.fixations['word_len'] = 0
        
        # loop through each fixation and match it to the closed word 
        for row_index, fix in self.fixations.iterrows():
            # get the fixtaion position x and y
            x_eyelink = fix['xAvg']
            y_eyelink = fix['yAvg']
            # convert position x and y into image pixel unit
            fix_x, fix_y = self.convert_eyelink_to_image_pixel(x_eyelink, y_eyelink)
            
            # call function find the matched index
            matched_index = ra.find_match(self.true_words, (fix_x, fix_y))
            
            if matched_index >= 0:
                # store matched word info into fixations 
                word = self.true_words['words'].iloc[matched_index]
                self.fixations.at[row_index, 'fixed_word'] = word
                self.fixations.at[row_index, 'fixed_word_index'] = matched_index
                self.fixations.at[row_index, 'zipf'] = self.true_words['zipf'].iloc[matched_index]
                self.fixations.at[row_index, 'word_len'] = len(word)
                
                # store matched fixation info into true_words
                if np.isnan(self.true_words.loc[matched_index, 'word_fix_times']):
                    self.true_words.at[matched_index, 'word_fix_times'] = 1
                    self.true_words.at[matched_index, 'fix_duration'] = fix['duration'] / 1000 # convert to seconds
                else:
                    self.true_words.at[matched_index, 'word_fix_times'] += 1
                    self.true_words.at[matched_index, 'fix_duration'] += fix['duration'] / 1000 # convert to seconds
                
    
    def regressions_in_word(self):
        '''
        loop through all the fixations keep record of direction of fixations.
        In word means participant goes to a previous part of the word

        input: self - allows access to the fixation list
        output: None - but does update the self variables of:
                        self.in_word_regression - the fixations that are with-in word
                        self.out_word_regression - the fixations that are out of word
        '''
        # declare empty list to store in and out word regression words
        in_word_regression = []
        out_word_regression = []
        
        # create a temporary dataframe to store fixations from valid time win
        df_fixations = self.fixations.loc[(self.fixations['in_win']==self.win_type)]
        
        # use the first fixation word as reference
        prev_fix = df_fixations.iloc[0]
        
        # loop through all the fiaxtions and compare with 
        for _, fix in df_fixations[1:].iterrows():
            
            # get the index of previous fixation word
            prev_index = prev_fix['fixed_word_index']
            
            # get the index of current fixation word
            index = fix['fixed_word_index']
            
            # check for in-word regression
            if (prev_index == index):
                in_word_regression.append(fix)
            # check for out-word regression
            elif (index < prev_index):
                out_word_regression.append(fix)
            
            # update the previous fixation word
            prev_fix = fix


        self.in_word_regression = in_word_regression
        self.out_word_regression = out_word_regression
        

    def extract_reported_features(self):
        '''
        Change column 'in_win' for self.feature_data and self.fixations
        to 1 only from reported mind-wandering time window. Call this function 
        before calculate_features if self.mw_reported is True. 
        
        input: self - allows access to all the object variable

        Returns
        -------
        None. But it does change the column in the following fields so that 
        features occuring between self.mw_onset and self.mw_offset selected.
            self.fixations
            self.feature_data

        '''
        # for invalid reported MW time window, we treat it as non mind-wandering
        # sample by taking data before the reported onset
        # if not self.valid_mw:
        #     self.mw_offset = self.mw_onset
        #     self.mw_onset = self.time_start
        
        # decide reset the col or not
        # if the sumation of all values is equal to the length, meaning all
        # fields are 1, reset the col to 0 to store information about the win
        # otherwise, there are already information stored in the col
        is_reset = np.sum(self.fixations['in_win']) == len(self.fixations['in_win'])
        
        # update features
        for df in [self.fixations, self.blinks, self.saccades, self.pupils]:
            # change the label to 0 if needed
            if is_reset:
                df['in_win'] = 0
            
            # select features within the reported time window
            # for pupils only
            if df.equals(self.pupils):
                valid_indices = (df['tSample'] >= self.mw_onset*1000) &\
                                (df['tSample'] <= self.mw_offset*1000)
            else:
                valid_indices = (df['tStart'] >= self.mw_onset*1000) &\
                                (df['tStart'] <= self.mw_offset*1000)
            # update the 'in_win' column
            df.loc[valid_indices, 'in_win'] = self.win_type
    
        
    
    def calculate_features(self):
        '''
        Calculate various features (list of features shown below)

        input: self - allows access to all the object variable

        output: NONE, but it does change the following object variables
                self.num_fixations - total number of fixations in the page
                self.pupil_sizes - find the pupil sizes over the page
                self.pupil_mean - mean of the sizes
                self.num_blinks - total number of blinks during the page
                self.mean_blink_duration - mean time of the blinks
                self.num_saccades - total number of saccades

        '''
            
        # check for valid reported mind-wandering
        if self.mw_reported:
            # apply the function to extract features from the reported time
            # window only 
            self.extract_reported_features()
        
        # get the fixations mask
        # num fixations are already counted for
        fix_mask = self.fixations['in_win']==self.win_type
        self.num_fixations = np.sum(fix_mask)


        # pupil sizes over time
        self.pupil_sizes = self.pupils.loc[(self.pupils['in_win']==self.win_type),
                                           'pupil']
        # mean pupil size
        self.pupil_mean = np.mean(self.pupil_sizes)

        # pupil Slope
        if (len(self.pupil_sizes) > 1):
            slope, intercept = np.polyfit(np.arange(0,len(self.pupil_sizes)),self.pupil_sizes, 1)
            self.pupil_slope = slope


        # num blinks already counted
        blink_mask = self.blinks['in_win']==self.win_type
        self.num_blinks = np.sum(blink_mask)

        # blink duration (duration of each blink)
        if self.num_blinks == 0:
            self.mean_blink_duration = 0
        else:
            self.mean_blink_duration = np.mean(self.blinks.loc[blink_mask,'duration']) /1000


        # num saccads already counter
        self.num_saccades = np.sum(self.saccades['in_win']==self.win_type)

        
        # get fixations within the time window 
        fix_df = self.fixations.loc[fix_mask]
        # sensitivity of word frequency
        # exclude fixations on the word that has no zipf score
        fix_word_df = fix_df.loc[fix_df['zipf'] != 0]
        # calc correlation coeffiecient r between zipf score and word fixation duration
        self.zipf_duration_correlation = fix_word_df['zipf'].corr(fix_word_df['duration'])
        
        # sensitivity of word length
        # exclude fixations not on the word
        fix_word_df = fix_df.loc[fix_df['word_len'] > 0]
        # calc correlation coeffiecient r between word length and word fixation duration
        self.word_length_duration_correlation = fix_word_df['word_len'].corr(fix_word_df['duration'])


    def normalize_data(self):
        '''
        normalize some of the data according to the following notes
        input: self - allow access to object information
        output: None, but does change self variables:
                self.norm_blink_freq - blink frequency for the duration of the page
                self.norm_num_word_fix - number of words fixated on for the total number of words
                self.norm_saccade_count - number of saccades for the duration of the page
                self.norm_in_word_regression - number of in word regressions for the number of fixations
                self.norm_out_word_regression - number of out of word regressions for the number of fixations

        '''
        
        # for reported mind-wandering, normalize features to the time window
        if self.mw_reported:
            self.duration = self.mw_offset - self.mw_onset     # all in seconds
            
        self.norm_blink_freq = self.num_blinks / self.duration                              # blinks per second of page
        self.norm_saccade_count = self.num_saccades / self.duration                         # saccade per second of page
        self.norm_in_word_regression = len(self.in_word_regression) / self.num_fixations    # in word fixations out of total fixations
        self.norm_out_word_regression = len(self.out_word_regression) / self.num_fixations  # out word fixations per total fixations
        # normailzed total viewing (averaged sum of all fixations on a word)
        df_fix = self.fixations
        fixed_word_indices = np.unique(df_fix.loc[(df_fix['in_win']==self.win_type),
                                                  'fixed_word_index'])
        fixed_word_indices = fixed_word_indices[fixed_word_indices < len(self.true_words)]
        self.norm_num_word_fix = len(fixed_word_indices) / self.duration                           # percentage of fixated words over all words
        self.norm_total_viewing = np.mean(self.true_words.loc[fixed_word_indices, 'fix_duration'])
        
        
