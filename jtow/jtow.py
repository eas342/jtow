import os
#os.environ['CRDS_PATH'] = '/fenrirdata1/kg_data/crds_cache/' #These pathways should be defined in your ~./bash profile. If not, you can set them within the notebook.
#os.environ['CRDS_SERVER_URL']= 'https://jwst-crds.stsci.edu'
#os.environ['CRDS_CONTEXT']='jwst_0756.pmap' #Occasionally, the JWST CRDS pmap will be updated. Updates may break existing code. Use this command to revert to an older working verison until the issue is fixed.


import jwst
print(jwst.__version__) #Print what version of the pipeline you are using.

from jwst.pipeline.calwebb_detector1 import Detector1Pipeline #Stage 1
from jwst.pipeline.calwebb_image2 import Image2Pipeline #Stage 2
from jwst.pipeline.calwebb_tso3 import Tso3Pipeline #Stage 3
from jwst.associations.asn_from_list import asn_from_list #Association file imports
from jwst.associations.lib.rules_level2_base import DMSLevel2bBase

#General
from astropy.io import fits, ascii
from astropy.table import Table
import matplotlib.pyplot as plt
import csv
import numpy as np
import asdf
import astropy.units as u
import glob
import time
import yaml
import pdb
from scipy import ndimage
from copy import deepcopy
from ._resources import resource_filename
from configparser import ConfigParser

# Individual steps that make up calwebb_detector1
from jwst.dq_init import DQInitStep
from jwst.saturation import SaturationStep
from jwst.superbias import SuperBiasStep
from jwst.ipc import IPCStep                                                                                    
from jwst.refpix import RefPixStep                                                                
from jwst.linearity import LinearityStep
from jwst.persistence import PersistenceStep
from jwst.dark_current import DarkCurrentStep
from jwst.jump import JumpStep
from jwst.ramp_fitting import RampFitStep
from jwst import datamodels

import warnings

# In[359]:
import gc


## ES custom pipeline
from tshirt.pipeline import phot_pipeline
from tshirt.pipeline.instrument_specific import rowamp_sub
import tqdm
from splintegrate import splintegrate
from photutils.background import Background2D, MedianBackground
from astropy.stats import SigmaClip

from . import quick_ff_divide
from . import temporal_clean
from . import make_WL_cube

path_to_defaults = "params/default_params.yaml"
defaultParamPath = resource_filename('jtow',path_to_defaults)


def read_yaml(filePath):
    with open(filePath) as yamlFile:
        yamlStructure = yaml.safe_load(yamlFile)
    return yamlStructure

def log_output(TargetName):
    """
    Output the JWST pipeline log infromation to a seperate file.
    
    Parameters
    ---------
    TargetName: str
        Name of the target
    """
    config_object = ConfigParser()
    
    #Required sections for the configuration file
    config_object["*"] = {"handler": "file:{}_pipeline.log".format(TargetName), "level": "INFO"}
    
    #Write the above sections to stpipe-log.cfg file
    pwd = os.getcwd() #current working directory
    
    #Write the file to the working directory
    with open(pwd+'/stpipe-log.cfg'.format(TargetName), 'w') as conf:
        config_object.write(conf)
        
    print("A configuration file stpipe-log.cfg and a log output file {}_pipeline.log for the JWST Pipeline will be created in the working directory".format(TargetName, TargetName))

class jw(object):
    def __init__(self,paramFile=defaultParamPath,directParam=None):
        """
        An wrapper object to run the jwst pipeline (with some modifications)
        
        Parameters
        -----------
        paramFile: str
            Location of the YAML file containing the parameters.
        
        directParam: dict
            A dictionary of parameters. Overrides the paramFile
        """
        self.get_parameters(paramFile,directParam=directParam)
        
        defaultParams = read_yaml(defaultParamPath)
        
        for oneKey in defaultParams.keys():
            if oneKey not in self.param:
                self.param[oneKey] = defaultParams[oneKey]
        
        ## check that there are no unexpected parameters
        for oneKey in self.param:
            if oneKey not in defaultParams.keys():
                warnings.warn("{} not an expected parameter".format(oneKey))

        if self.param['add_noutputs_keyword'] == True:
            warnings.warn("This code will modify the uncal file NOUTPUTS. This is DANGEROUS. Only use for older mirage simulations that lacked NOUTPUTS keyword")

        self.set_up_crds()
        self.set_up_dirs()
        self.get_files()
        
        self.make_descrip()
        self.make_output_search_string()
        
        self.max_cores = self.param['maxCores']
        
        self.make_roeba_masks()
        
        if self.param['custBias'] == 'cycleBias':
            self.check_biasCycle()
        
        if self.param['simpleSlopes'] == None:
            self.do_simple_ramp_fit = False
            self.do_full_ramp_fit = True
        elif self.param['simpleSlopes'] == 'Both':
            self.do_simple_ramp_fit = True
            self.do_full_ramp_fit = True
        elif self.param['simpleSlopes'] == 'Only':
            self.do_simple_ramp_fit = True
            self.do_full_ramp_fit = False
        elif self.param['simpleSlopes'] == 'LastGroup':
            self.do_simple_ramp_fit = True
            self.do_full_ramp_fit = False
            self.do_simple_ramp_fit = 'LastGroup'
        else:
            raise Exception("Unrecognized simpleSlopes option {}. Options are None, Both and Only".format(simpelSlopes))
        

        
    def set_up_crds(self):
        """ Set up the CRDS context """
        if self.param['crdsContext'] is None:
            pass
        else:
            ## copy the previous state
            os.environ['CRDS_CONTEXT'] = self.param['crdsContext']
            import crds
    

    
    def get_parameters(self,paramFile,directParam=None):
        if directParam is None:
            self.paramFile = paramFile
            self.param = read_yaml(paramFile)
        else:
            self.paramFile = 'direct dictionary'
            self.param = directParam
        
         
    
    def check_biasCycle(self):
        self.biasCycleSearch = self.param['biasCycleSearch']
        searchResult = np.sort(glob.glob(self.biasCycleSearch))
        if len(searchResult) != 2:
            warnings.warn('Found something other than 2 files for the biasCycleSearch')
        
    
    def set_up_dirs(self):
        """
        Set up directories
        """
        self.output_dir = self.param["outputDir"]
        
        self.diagnostic_dir = os.path.join(self.param["outputDir"],'diagnostics')
        self.splitDir = os.path.join(self.param['outputDir'],'split_output')
        
        ## make sure the directories exist
        for oneDir in [self.output_dir,self.diagnostic_dir]:
            if os.path.exists(oneDir) == False:
                os.makedirs(oneDir)
        
    
    def get_files(self):
        
        all_uncal_files = [] 
        #output_dir = '/fenrirdata1/es_tso/sim_data/mirage_035_hatp14_short_for_pipe_tests/stsci_proc/'
        #output_dir = '/fenrirdata1/es_tso/sim_data/mirage_032_hatp14_car33_no_backg/stsci_proc/'
        #output_dir = '/fenrirdata1/es_tso/sim_data/mirage_032_hatp14_car33_no_backg/stsci_proc_003_es_refcor/'
        #rawFileSearch = "/fenrirdata1/es_tso/sim_data/mirage_029_hd189733b_transit/raw/*nrca1_uncal.fits"
        #output_dir = '/fenrirdata1/es_tso/sim_data/mirage_029_hd189733b_transit/proc_roeba_nrca1/'
        #rawFileSearch = "/fenrirdata1/es_tso/sim_data/mirage_029_hd189733b_transit/raw/*nrca1_uncal.fits"
        #rawFileSearch = "/fenrirdata1/es_tso/sim_data/mirage_037_hatp14_lower_well_frac/raw/*nrca3_uncal.fits"
        #output_dir = "/fenrirdata1/es_tso/sim_data/mirage_037_hatp14_lower_well_frac/proc_roeba_nrca3"

        
        rawList = np.sort(glob.glob(self.param['rawFileSearch']))
        
        for fitsName in rawList: #Grabbing only these files from the directory
            if self.param['add_noutputs_keyword'] == True:
                HDUList = fits.open(fitsName, 'update')
                #This was not input at the time of the simulation. Therefore, we manually must input this information.
                HDUList[0].header['NOUTPUTS'] = (self.param['noutputs'], 'Number of output amplifiers') 
                HDUList.close()
            all_uncal_files.append(fitsName)
    
        self.all_uncal_files = sorted(all_uncal_files) #sort files alphabetically.
        
    def make_output_search_string(self):
        if self.param['simpleSlopes'] == 'LastGroup':
            searchString = '*_lstGrp_slopes.fits'
            searchStringRate = '*0_rampfitstep.fits'
        elif self.param['pipelinePath'] == 'MIRI-Stage1':
            searchString = '*_rateints.fits'
            searchStringRate = '*_rate.fits'
        else:
            searchString = '*1_rampfitstep.fits'
            searchStringRate = "*0_rampfitstep.fits"
        self.jwOutSearchString = searchString
        self.jwOutSearchStringRate = searchStringRate
    
    def make_descrip(self):
        """
        Make a description for diagnostics and saving info
        """
        self.firstUncal = os.path.basename(self.all_uncal_files[0])
        self.descrip = self.firstUncal.replace('_uncal.fits','')
    
    def make_roeba_masks(self):
        """
        Make masks for Row-by-row, odd-even by amplifier correction (ROEBA)
        
        """
        if ((self.param['customROEBAmask'] is not None) &
            (self.param['customROEBAmask'] != False)):
            custMask = fits.getdata(self.param['customROEBAmask'])
            ROEBAmask = np.array(custMask,dtype=bool)
            self.bad_dq_mask = np.zeros_like(ROEBAmask,dtype=bool)
            self.photParam = None
        elif self.param['autoROEBAmasks'] == True:
            firstHead = fits.getheader(self.all_uncal_files[0])
            if self.param['forceHeaderChange'] is None:
                pass
            else:
                for oneKey in self.param['forceHeaderChange'].keys():
                    firstHead[oneKey] = self.param['forceHeaderChange'][oneKey]
                
            firstHead_sci = fits.getheader(self.all_uncal_files[0],extname='SCI')
            Nx = firstHead_sci['NAXIS1']
            Ny = firstHead_sci['NAXIS2']
            if self.param['noutputs'] is None:
                if 'NOUTPUTS' in firstHead:
                    self.param['noutputs'] = firstHead['NOUTPUTS']
                else:
                    raise Exception("NOUTPUTS not found in first header. Try setting it manually with noutputs")
            
            if self.param['ROEBAmaskfromRate'] != None:
                HDUList = fits.open(self.param['ROEBAmaskfromRate'])
                rateDat = HDUList['SCI'].data
                
                self.photParam = None
                ROEBAmask = (rateDat < self.param['ROEBAmaskfromRateThreshold'])
                
                self.bad_dq_mask = HDUList['DQ'].data > 0

                HDUList.close()
            elif self.param['photParam'] != None:
                self.photParam = self.param['photParam']
                ROEBAmask = None
            elif firstHead['PUPIL'] == 'GRISMR':
                grismsFilterList = ['F322W2','F444W']
                if firstHead['FILTER'] in grismsFilterList:
                    self.photParam = None
                    mask1 = np.ones([Ny,Nx],dtype=bool)
                    
                    #mask1[0:4,:] = False
                    useSideRef = self.param['useGrismRefpx']
                    
                    if (useSideRef == True) & (firstHead['FILTER'] == 'F322W2'):
                        pass ## keep mask1[:,0:4] = True
                    else:
                        mask1[:,0:4] = False
                    
                    if (useSideRef == True) & (firstHead['FILTER'] == 'F444W'):
                        pass ## keep mask1[:,-4:] = True
                    else:
                        mask1[:,-4:] = False
                    
                    if self.param['recenteredNIRCamGrism'] == True:
                        if firstHead['FILTER'] == 'F322W2':
                            mask1[4:,90:1999] = False
                        elif firstHead['FILTER'] == 'F444W':
                            mask1[4:,575:2018] = False
                        else:
                            raise NotImplementedError
                    else:
                        if firstHead['FILTER'] == 'F444W':
                            mask1[4:,637:2045] = False
                        elif firstHead['FILTER'] == 'F322W2':
                            mask1[4:,4:1846] = False
                        else:
                            raise NotImplementedError
                    
                    ROEBAmask = mask1
                
                    self.bad_dq_mask = np.zeros_like(ROEBAmask,dtype=bool)
                
                else:
                    raise NotImplementedError
            ## NOTE TO SELF: I SHOULD CHECK ALL HEADERS, NOT JUST ONE!! Will fix this later
            
            elif firstHead['EXP_TYPE'] == 'NRC_TSIMAGE':
                if firstHead['PUPIL'] == 'WLP8':
                    backRadii = [100,101]
                elif (firstHead['PUPIL'] == 'CLEAR') & (firstHead['FILTER'] == 'WLP4'):
                    backRadii = [49,50]
                else:
                    backRadii = [12,13]
                
                xLoc = firstHead_sci['XREF_SCI']
                yLoc = firstHead_sci['YREF_SCI']
                
                #photParam = {'refStarPos': [[67.0 - 1.0,30.0 - 1.0]],'backStart':49,'backEnd': 50,
                self.photParam = {'refStarPos': [[xLoc-1,yLoc-1]],'backStart':backRadii[0],'backEnd': backRadii[1],
                                  'FITSextension': 1,
                                  'isCube': True,'cubePlane':0,'procFiles':'*.fits'}
                refpixMask = np.ones([Ny,Nx],dtype=bool)
                refpixMask[:,0:4] = False
                refpixMask[:,-4:] = False
                ROEBAmask = refpixMask
                
                self.bad_dq_mask = np.zeros_like(ROEBAmask,dtype=bool)
            else:
                raise Exception("Unrecognized header metadata to create an automatic ROEBA mask")

        else:
            self.photParam = None
            ROEBAmask = None
            self.bad_dq_mask = None
        
        if ROEBAmask is None:
            minGoodRowsAllowed = None
        else:
            minGoodRowsAllowed = (ROEBAmask.shape[0] - self.param['ROEBAbadRowsAllowed'])
        if (self.param['ROEBAmaskGrowthSize'] is None) | (ROEBAmask is None):
            self.ROEBAmask = ROEBAmask
        else:
            grown_mask = self.grow_mask(ROEBAmask)
            good_rows = np.sum(np.sum(grown_mask,axis=1) >= 4)
            
            if good_rows <= minGoodRowsAllowed:
                warnMessage = 'grown ROEBA mask has too few rows to fit for {}. Skipping the growth'.format(self.descrip)
                print(warnMessage)
                warnings.warn(warnMessage)
                self.ROEBAmask = ROEBAmask
            else:
                self.ROEBAmask = grown_mask
        
        if self.ROEBAmask is None:
            pass
        else:
            self.good_rows = np.sum(np.sum(self.ROEBAmask,axis=1) >= 4)
            
            if self.good_rows <= minGoodRowsAllowed:
                warnMessage = 'final ROEBA mask has too few rows to fit for {}. Setting it to None and turning off ROEBA'.format(self.descrip)
                print(warnMessage)
                warnings.warn(warnMessage)
                self.ROEBAmask = None
                self.param['ROEBACorrection'] = False
        
        if (self.param['ROEBAmaskfromRate'] != None) & (self.should_i_try_roeba()):
            HDUList = fits.open(self.param['ROEBAmaskfromRate'])
            rateDat = HDUList['SCI'].data
            
            if self.param['ROEBApreserveBackg'] == True:
                ## Use Chris Willott's parameters for the background
                sigma_clip_forbkg = SigmaClip(sigma=3., maxiters=5)
                bkg_estimator = MedianBackground()
                try:
                    bkg = Background2D(rateDat, (34, 34),filter_size=(5, 5), 
                                    mask=(self.ROEBAmask == False), 
                                    sigma_clip=sigma_clip_forbkg, 
                                    bkg_estimator=bkg_estimator)
                except ValueError:
                    ## if this fails because of too many masked pixels, try high 
                    # percentile
                    bkg = Background2D(rateDat, (34, 34),filter_size=(5, 5), 
                                    mask=(self.ROEBAmask == False), 
                                    sigma_clip=sigma_clip_forbkg, 
                                    bkg_estimator=bkg_estimator,
                                    exclude_percentile=80.0)
                self.backgRate = bkg.background

            HDUList.close()


        self.save_roeba_masks()
        
    
    def save_diagnostic_img(self,diagnostic_img,suffix,
                            saveDtype=int):
        """
        Save a diagnostic file
        """
        primHDU = fits.PrimaryHDU(np.array(diagnostic_img,dtype=saveDtype))
        outPath = os.path.join(self.diagnostic_dir,'{}_{}.fits'.format(self.descrip,suffix))
        print("Saving {} to {}".format(suffix,outPath))
        primHDU.writeto(outPath,overwrite=True)
        
        del primHDU
    
    def grow_mask(self,img):
        """
        Grow the mask to extend into the wings
        
        Parameters
        ----------
        img: numpy 2D array
            Mask image to be grown
        """
        
        ## construct a round tophat kernel, rounded to the nearest pixel
        growth_r = self.param['ROEBAmaskGrowthSize']
        ksize = int(growth_r * 2 + 4)
        y, x= np.mgrid[0:ksize,0:ksize]
        midptx = ksize/2. - 0.5
        midpty = midptx
        r = np.sqrt(((x-midptx)**2 + (y-midpty)**2))
        k = r < growth_r
        
        if self.param['saveROEBAdiagnostics'] == True:
            self.save_diagnostic_img(k,'roeba_mask_growth_kernel')
            self.save_diagnostic_img(img,'roeba_mask_before_growth')
        
        ## Keep in mind, the source=False and Backg=True (as of 2022-03-03)
        
        ## the source pixels are 0 = False, so we want to grow those
        ## but don't grow the bad pixels or isolated pixels
        border = np.array([[1,1,1],[1,0,1],[1,1,1]])
        has_neighbors = ndimage.convolve(np.array(img == 0),border,mode='constant',cval=0.0)
        
        arr_to_convolve = (img == 0) & (self.bad_dq_mask == False) & has_neighbors
        grown = (ndimage.convolve(np.array(arr_to_convolve,dtype=int), k, mode='constant', cval=0.0))
        
        # Now that we've grown the source pixels, we want to find the background pixels again
        # Maybe the mask should have been with the source=False, background=True from the start
        #, but this is the way it works currently (2022-03-03)
        initialROEBAmask = (grown == 0)
        # Have to add the original bad DQ mask in
        finalROEBAmask = initialROEBAmask & (img > 0)
        
        
        return finalROEBAmask 
        
    
    def save_roeba_masks(self):
        """
        Save the background mask used by ROEBA
        """
        if self.ROEBAmask is None:
            print("No ROEBA mask found, nothing to save")
        else:
            self.save_diagnostic_img(self.ROEBAmask,'roeba_mask')

            if self.param['ROEBApreserveBackg'] == True:
                self.save_diagnostic_img(self.backgRate,'roeba_backg',
                                         saveDtype=float)
            
    def lineInterceptBias(self,stepResult):
        """
        Fit a line to all pixels and use the intercept
        """
        data = stepResult.data
        
        result = deepcopy(data)
        
        for ind,oneInt in enumerate(data):
            nz, ny, nx = oneInt.shape
            x = np.arange(nz)
    
            flatDat = np.reshape(oneInt,[nz,nx * ny])
            pfit = np.polyfit(x,flatDat,1)
            intercept2D = np.reshape(pfit[1],[ny,nx])
            slope2D = np.reshape(pfit[0],[ny,nx])
            result[ind] = oneInt - intercept2D
        
        return result 
    
        
    def cycleBiasSub(self,stepResult):
        """
        Cycle through the bias pattern defined by biasCycle
        """
        int_start = stepResult.meta.exposure.integration_start
        cycleLen = len(self.param['biasCycle'])
        cycler_counter = np.mod(0 + int_start - 1,cycleLen)
        ngroups = stepResult.meta.exposure.ngroups
        data = stepResult.data
        
        result = deepcopy(data)
        
        for ind,oneInt in enumerate(data):
            biasType = self.param['biasCycle'][cycler_counter]
            biasPath = self.biasCycleSearch.replace('?',biasType)
            
            
            datBias = fits.getdata(biasPath)
            tiledBias = np.tile(datBias,[ngroups,1,1])
            
            result[ind] = oneInt - tiledBias
            
            cycler_counter = np.mod(cycler_counter + 1,cycleLen)
            
        return result
    
    def calculate_slope_from_last_group(self,x,ramp4D,nint,ngroup,ny,nx):
        """
        Save the last group of all integrations
        """

        rampLast = ramp4D.data[:,-1] / x[-1]

        return [rampLast]


    def calculate_simple_ramp_fit(self,x,ramp4D,nint,ngroup,ny,nx):
        """
        Calculate the line fit to the ramp
        """
        rampfit3D_slope = np.zeros([nint,ny,nx])
        rampfit3D_intercept = np.zeros([nint,ny,nx])
        for intNum in tqdm.tqdm(np.arange(nint)):
            oneInt = ramp4D.data[intNum]
            
            flatDat = np.reshape(oneInt,[ngroup,nx * ny])
            pfit = np.polyfit(x,flatDat,1)
            intercept2D = np.reshape(pfit[1],[ny,nx])
            slope2D = np.reshape(pfit[0],[ny,nx])
            rampfit3D_slope[intNum] = slope2D
            rampfit3D_intercept[intNum] = intercept2D
        
        return [rampfit3D_slope, rampfit3D_intercept]

    def simple_ramp_fit(self,ramp4D,uncal_name):
        self.custom_ramp_fit(ramp4D,uncal_name,method='simple slope')

    def custom_ramp_fit(self,ramp4D,uncal_name,method='simple slope'):
        """ Calculate my own fit to a ramp """
        
        nint, ngroup, ny, nx = ramp4D.shape
        ramp4D.meta.exposure
        
        tgroup = ramp4D.meta.exposure.group_time
        tframe = ramp4D.meta.exposure.frame_time
        x = np.arange(ngroup) * tgroup + tframe
        
        if method == 'simple slope':
            fits3DResults = self.calculate_simple_ramp_fit(x,ramp4D,nint,ngroup,ny,nx)
            result_names = ['_simple_slopes.fits','_simple_intercepts.fits']
        elif method == 'last group':
            fits3DResults = self.calculate_slope_from_last_group(x,ramp4D,nint,ngroup,ny,nx)
            result_names = ['_lstGrp_slopes.fits']

        else:
            raise Exception("Unrecognized ramp fit method {}".format(method))
            
        ## Save the result
        origHead = fits.getheader(uncal_name)
        
        ## save the DQ
        if hasattr(ramp4D,'groupdq'):
            saveDQ = True
            DQ_res = np.bitwise_or.reduce(ramp4D.groupdq,axis=1)
            dqHDU = fits.ImageHDU(DQ_res)
            dqHDU.name = 'DQ'
        else:
            saveDQ = False
        
        if hasattr(ramp4D,'int_times'):
            saveIntTimes = True
            intTimesHDU = fits.TableHDU(ramp4D.int_times)
            intTimesHDU.name = 'INT_TIMES'  
        else:
            saveIntTimes = False

        for ind,outSuffix in enumerate(result_names):
            result3D = fits3DResults[ind]
            
            outName_result = ramp4D.meta.filename.replace('.fits',outSuffix).replace('_uncal','')
            outPath_result = os.path.join(self.output_dir,outName_result)
            primHDU = fits.PrimaryHDU(None,origHead)
            resultHDU = fits.ImageHDU(result3D)
            resultHDU.name = "SCI"
            HDUList_result = fits.HDUList([primHDU,resultHDU])
            ## Also save the DQ
            if saveDQ == True:
                HDUList_result.append(dqHDU)
            if saveIntTimes == True:
                HDUList_result.append(intTimesHDU)
            
            print("Saving result to {}".format(outPath_result))
            HDUList_result.writeto(outPath_result,overwrite=True)
            
            del HDUList_result
    
    def custom_DQmasking(self,dq_init):
        """
        Mask out bad pixels that were specified manually
        
        Parameters
        ----------
        dq_init: data model from DQInitStep
            The result of the DQ initialization step to modify with custom masking
        """
        
        if hasattr(dq_init,'groupdq') == None:
            print('No groupdq attribute found')
            return dq_init
        elif self.param['custBadPixels'] is None:
            return dq_init
        else:
            custBadPixels = self.param['custBadPixels']
            newDQ = deepcopy(dq_init.groupdq)
             # Set the first bit (DO NOT USE) to 1 for bad pixels
            for x, y in custBadPixels:
                newDQ[:,:,y,x] = newDQ[:,:,y,x] | 1
            dq_init.groupdq = newDQ
            
            return dq_init

    def should_i_try_roeba(self):
        """
        check values of of ROEBACorrection parameter
        """
        if self.param['ROEBACorrection'] == 'GROEBA':
            return True
        elif self.param['ROEBACorrection'] == True:
            return True
        else:
            return False
        

    def run_roeba(self,superbias):
        """
        Do the ROEBA (row-by-row, odd/even by amplifier algorithm)
        
        Parameters
        -----------
        superbias: jwst cube model (I think)
            The result of the superbias subtraction to run w/ ROEBA
        
        
        """
        # try using a copy of the bias results as the refpix output
        # refpix = refpix_step.run(superbias)
        # refpix_res = deepcopy(refpix)
        # the old way was to run the refpix and then replace it
        refpix_res = deepcopy(superbias)
        
        
        ## (instead of 

        # First, make sure that the aperture looks good. Here I have cheated and used a final rampfit result.

        # In[389]:

        if self.photParam is None:
            phot = None
        else:
            phot = phot_pipeline.phot(directParam=self.photParam)


        # In[390]:

        nints,ngroups,ny,nx = superbias.data.shape
        #phot.showStamps(showPlot=True,boxsize=200,vmin=0,vmax=1)


        # Everything inside the larger blue circle will be masked when doing reference pixel corrections

        # In[391]:
        
        
        ## have to transpose NIRISS and NIRSpec, but not NIRCam
        badRowsAllowed = self.param['ROEBAbadRowsAllowed']
        if superbias.meta.instrument.name == "NIRCAM":
            transposeForROEBA = False
            backgMask = self.ROEBAmask
            GPnsmoothKern=None
        else:
            transposeForROEBA = True
            if self.ROEBAmask is None:
                backgMask = self.ROEBAmask
            else:
                backgMask = self.ROEBAmask.T
            GPnsmoothKern = 5
        
        if self.param['ROEBApreserveBackg'] == True:
            group_time = superbias.meta.exposure.group_time
            frame_time = superbias.meta.exposure.frame_time
            #ngroups = superbias.meta.exposure.ngroups done above
            nframes = superbias.meta.exposure.nframes
            #groupgap = superbias.meta.exposure.groupgap
            #nints = superbias.data.shape[0] ## use the array size because segmented data could have fewer ints
            #nints = superbias.meta.exposure.nints (done above)
            tarr = np.arange(ngroups) * group_time + (nframes) * 0.5 * frame_time
            #nY, nX = superbias.data.shape done above
            tarr_3D = np.tile(tarr,[ny,nx,1]).transpose(2,0,1)
            backg3D = np.tile(self.backgRate,[ngroups,1,1]) * tarr_3D
            backg4D = np.tile(backg3D,[nints,1,1,1])

            ROEBA_input = superbias.data - backg4D
        else:
            ROEBA_input = superbias.data

        for oneInt in tqdm.tqdm(np.arange(nints)):
            if self.param['ROEBAK'] == True:
                iterations = 2
                fastRead = [False,True]
                intermediate_result = np.zeros([ngroups,ny,nx])
                slowReadModelCube = np.zeros([ngroups,ny,nx])
            else:
                iterations=1
                fastRead = [True]
            
            roeba_one_int = np.zeros([ngroups,ny,nx])
            
            for oneIteration in np.arange(iterations):
                doFastRead = fastRead[oneIteration]
                
                if (self.param['ROEBAK'] == True) & (oneIteration == 2-1):
                    kTCadjustment = np.median(intermediate_result,axis=0)
                    cubeToCorrect = intermediate_result - kTCadjustment
                    
                    if self.param['saveROEBAdiagnostics'] == True:
                        origName = deepcopy(refpix_res.meta.filename)
                        if '.fits' in origName:
                            outName = origName.replace('.fits','_kTC_int_{:04d}.fits'.format(oneInt))
                        else:
                            outName = 'ROEBA_kTC_int_{:04d}.fits'.format(oneInt)
        
                        outPath = os.path.join(self.output_dir,'diagnostics',outName)
                        HDUList = fits.PrimaryHDU(kTCadjustment)
                        HDUList.writeto(outPath,overwrite=True)
                    
                else:
                    cubeToCorrect = ROEBA_input[oneInt]
                
                for oneGroup in np.arange(ngroups):
                    
                    if transposeForROEBA == True:
                        imgToCorrect = cubeToCorrect[oneGroup,:,:].T
                    else:
                        imgToCorrect = cubeToCorrect[oneGroup,:,:]
                    
                    if self.param['ROEBACorrection'] == 'GROEBA':
                        GROEBA = True
                    else:
                        GROEBA = False
                    
                    rowSub1, slowImg1, fastImg1 = rowamp_sub.do_backsub(imgToCorrect,
                                                             phot,amplifiers=self.param['noutputs'],
                                                             backgMask=backgMask,
                                                             saveDiagnostics=self.param['saveROEBAdiagnostics'],
                                                             returnFastSlow=True,
                                                             colByCol=self.param['colByCol'],
                                                             smoothSlowDir=self.param['smoothSlowDir'],
                                                             GROEBA=GROEBA,
                                                             GPnsmoothKern=GPnsmoothKern,
                                                             badRowsAllowed=badRowsAllowed)
                    
                    if transposeForROEBA == True:
                        rowSub = rowSub1.T
                        slowImg = slowImg1.T
                        fastImg = fastImg1.T
                    else:
                        rowSub = rowSub1
                        slowImg = slowImg1
                        fastImg = fastImg1
                    
                    if (self.param['ROEBAK'] == True) & (oneIteration == 2-1):
                        groupResult = intermediate_result[oneGroup] - fastImg
                    else:
                        groupResult = rowSub
                    
                    ## Save on the last iteration
                    if oneIteration == iterations - 1:
                        roeba_one_int[oneGroup,:,:] = groupResult
                    else:
                        intermediate_result[oneGroup,:,:] = rowSub
                        slowReadModelCube[oneGroup,:,:] = slowImg

            refpix_res.data[oneInt,:,:,:] = roeba_one_int
        
        if self.param['ROEBApreserveBackg'] == True:
            refpix_res.data = refpix_res.data + backg4D
        
        if self.param['saveROEBAdiagnostics'] == True:
            origName = deepcopy(refpix_res.meta.filename)
            if '.fits' in origName:
                outName = origName.replace('.fits','_refpixstep.fits')
            else:
                outName = 'ROEBAstep.fits'
        
            outPath = os.path.join(self.output_dir,outName)
            refpix_res.to_fits(outPath,overwrite=True)
        return refpix_res
    
    def collect_refpix_series(self):
        ## Get the reference pixel mask from a processed file
        
        procFileSearch = os.path.join(self.param['outputDir'],self.jwOutSearchStringRate)
        procFiles = np.sort(glob.glob(procFileSearch))
        if len(procFiles) == 0:
            raise Exception("No files found at {}. Try running the pipeline first".format(procFileSearch))
        else:
            oneRateFile = procFiles[len(procFiles) // 2]
            HDUList_one_rate = fits.open(oneRateFile)
            refpix_mask = (HDUList_one_rate['DQ'].data & 2**31) > 0
        
            oneHead = HDUList_one_rate[0].header
            nAmps = oneHead['NOUTPUTS']
            ampMasks = []
            if nAmps == 4:
                ampStarts = [0,512,1024,1536]
                ampEnds = [512,1024,1536,2048]
                nY, nX = HDUList_one_rate['SCI'].data.shape
                ygrid, xgrid = np.mgrid[0:nY,0:nX]
                for oneAmp in range(nAmps):
                    pxInAmp = ((xgrid >= ampStarts[oneAmp]) & 
                                (xgrid < ampEnds[oneAmp]))
                    thisAmpMask = pxInAmp & refpix_mask
                    ampMasks.append(thisAmpMask)
            else:
                ampMasks = [refpix_mask]

        refpix_mean_series = []
        refpix_median_series = []
        refpix_mean_Lside = []
        refpix_mean_Rside = []
        refpix_mean_bottom = []
        refpix_mean_slope = []
        refpix_mean_xgrad = []
        refpix_mean_ygrad_L = []
        refpix_mean_ygrad_R = []
        active_px_L = []
        active_px_R = []
        refpix_firstRead = []
        refpix_secRead = []
        refpix_lastRead = []

        int_count_arr = []
        nFile = len(self.all_uncal_files)
        ampMedian_series = [None] * nAmps

        for i in tqdm.tqdm(range(nFile)):
            uncal_file = self.all_uncal_files[i]
            HDUList = fits.open(uncal_file)


            dm_uncal = jwst.datamodels.open(HDUList)
            sciData = np.array(HDUList['SCI'].data,dtype=int)
            medRefpix = np.median(np.median(sciData[:,:,refpix_mask],axis=2),axis=1)
            meanRefpix = mean_2axes(sciData[:,:,refpix_mask])
            refpix_mean_series = np.append(refpix_mean_series,meanRefpix)
            refpix_median_series = np.append(refpix_median_series,medRefpix)

            refpix_firstRead = np.append(refpix_firstRead,mean_1axis(sciData[:,0,refpix_mask]))
            refpix_secRead = np.append(refpix_secRead,mean_1axis(sciData[:,1,refpix_mask]))
            refpix_lastRead = np.append(refpix_lastRead,mean_1axis(sciData[:,-1,refpix_mask]))

            diffImg = np.diff(sciData,axis=1) ## cds pairs
            
            meanDiffRefpix = mean_2axes(diffImg[:,:,refpix_mask])
            refpix_mean_slope = np.append(refpix_mean_slope,meanDiffRefpix)

            if oneHead['SUBSIZE1'] == 2048:

                refpixLSide = mean_3axes(sciData[:,:,:,0:4])
                refpixRSide = mean_3axes(sciData[:,:,:,-4:])
                refpix_mean_Lside = np.append(refpix_mean_Lside,refpixLSide)
                refpix_mean_Rside = np.append(refpix_mean_Rside,refpixRSide)
                refpixbottom = mean_3axes(sciData[:,:,0:4,:])
                refpix_mean_bottom = np.append(refpix_mean_bottom,refpixbottom)

                if nAmps == 4:
                    diffImgX = np.diff(sciData[:,:,:,0:512],axis=3)
                else:
                    diffImgX = np.diff(sciData,axis=1)
                mean_xgrad = mean_3axes(diffImgX[:,:,0:4,:])
                refpix_mean_xgrad = np.append(refpix_mean_xgrad,mean_xgrad)

                diffImgY = np.diff(sciData,axis=2)
                mean_ygrad_L = mean_3axes(diffImgY[:,:,:,0:4])
                mean_ygrad_R = mean_3axes(diffImgY[:,:,:,-4:])
                refpix_mean_ygrad_L = np.append(refpix_mean_ygrad_L,mean_ygrad_L)
                refpix_mean_ygrad_R = np.append(refpix_mean_ygrad_R,mean_ygrad_R)
                
                activePixLside = mean_3axes(sciData[:,:,4:10,4:512])
                active_px_L = np.append(active_px_L,activePixLside)
                activePixRside = mean_3axes(sciData[:,:,4:10,1538:2044])
                active_px_R = np.append(active_px_R,activePixRside)
            else:
                refpix_mean_Lside = np.nan
                refpix_mean_Rside = np.nan
                refpix_mean_bottom = np.nan
                refpix_mean_slope = np.nan
                refpix_mean_xgrad = np.nan
                refpix_mean_ygrad_L = np.nan
                refpix_mean_ygrad_R = np.nan
                active_px_L = np.nan
                active_px_R = np.nan
                warnings.warn('X dimension not 2048, not attempting to save side refpix and gradients')

            
            int_start = dm_uncal.meta.exposure.integration_start
            nint = sciData.shape[0]
            int_arr = int_start + np.arange(nint)
            int_count_arr = np.append(int_count_arr,int_arr)

            for oneAmp in range(nAmps):
                oneAmpMask = ampMasks[oneAmp]
                medianInAmp = np.median(np.median(sciData[:,:,oneAmpMask],axis=2),axis=1)
                ## akward way to turn [None,None,None,None] into [[list],[list],[list],[list]]
                if ampMedian_series[oneAmp] is None:
                    ampMedian_series[oneAmp] = medianInAmp
                else:
                    ampMedian_series[oneAmp] = np.append(ampMedian_series[oneAmp],
                                                         medianInAmp)

            HDUList.close()
        
        t = Table()
        t['int'] = int_count_arr
        
        t['median refpix'] = refpix_median_series
        t['mean refpix'] = refpix_mean_series

        for oneAmp in range(nAmps):
            t['Amp {}'.format(oneAmp)] = ampMedian_series[oneAmp]

        t['mean Lside'] = refpix_mean_Lside
        t['mean Rside'] = refpix_mean_Rside
        t['mean bottom'] = refpix_mean_bottom
        t['mean slope'] = refpix_mean_slope
        t['mean xgrad'] = refpix_mean_xgrad
        t['mean ygradL'] = refpix_mean_ygrad_L
        t['mean ygradR'] = refpix_mean_ygrad_R
        t['mean activeL'] = active_px_L
        t['mean activeR'] = active_px_R

        t['mean read 0'] = refpix_firstRead
        t['mean read 1'] = refpix_secRead
        t['mean read last'] = refpix_lastRead

        outName = '{}_refpix_series.csv'.format(self.descrip)
        outDir = os.path.join(self.param['outputDir'],'refpix')
        outPath = os.path.join(outDir,outName)
        if os.path.exists(outDir) == False:
            os.makedirs(outDir)
        print("Writing refpix table to {}".format(outPath))
        t.write(outPath,overwrite=True)

    
    def delete_object(self,obj,step=None):
        """
        Try to delete an object's data to free up memory
        """
        # if hasattr(obj,'data'):
        #     del obj.data
        # if hasattr(obj,'groupdq'):
        #     del obj.groupdq
        # if hasattr(obj,'err'):
        #     del obj.err
        # if hasattr(obj,'dq'):
        #     del obj.dq
        # if hasattr(obj,'refout'):
        #     del obj.refout
        #
        if step is None:
            del obj
        else:
            if step.skip == True:
                pass
            else:
                del obj
        
        gc.collect()
        pass
    
    def run_jwst_stage1(self,uncal_file):
        """
        Run JWST stage1
        """
        if self.param['pipelinePath'] == 'MIRI-Stage1':
            assert (jwst.__version__ > "1.13")
            if self.param['emicCorr'] == True:
                skipEmicCor = False
            else:
                skipEmicCor = True

            steps={'jump': {'rejection_threshold': self.param['jumpRejectionThreshold'], 
                            'save_results':self.param['saveJumpStep']},
                   'emicorr':{'skip': skipEmicCor},
                   'firstframe': {'skip': False},
                    'lastframe': {'skip': False},
                    'ramp_fit': {'maximum_cores': self.param['maxCores']}}
        else:
            raise NotImplementedError
        result = Detector1Pipeline.call(uncal_file,
                                        save_results=True,
                                        output_dir = self.output_dir,
                                        steps=steps)
#                                         logcfg='logsettings.cfg',

#                                               'ramp_fit': {'maximum_cores': 'quarter'}})

    def run_jwst_step_by_step(self,uncal_file):
        """
        Run JWST step by step
        """
        # Using the run() method. Instantiate and set parameters
        dq_init_step = DQInitStep()
        dq_init = dq_init_step.run(uncal_file)
        
        dq_init2 = self.custom_DQmasking(dq_init)
        
        
        # ## Saturation Flagging
        # Using the run() method
        saturation_step = SaturationStep()
        # Call using the the output from the previously-run dq_init step
        saturation = saturation_step.run(dq_init2)
        self.delete_object(dq_init2) ## try to save memory

        # Using the run() method
        superbias_step = SuperBiasStep()
        
        if self.param['custBias'] is None:
            pass
        elif self.param['custBias'] == 'selfBias':
            superbias_step.skip = True
            saturation.data = saturation.data - saturation.data[0][0]
        elif self.param['custBias'] == 'cycleBias':
            superbias_step.skip = True
            saturation.data = self.cycleBiasSub(saturation)
        elif self.param['custBias'] == 'lineIntercept':
            superbias_step.skip = True
            saturation.data = self.lineInterceptBias(saturation)
        else:
            superbias_step.override_superbias = self.param['custBias']
        
        if self.param['saveBiasStep'] == True:
            superbias_step.output_dir = self.output_dir
            superbias_step.save_results = True
            if self.param['custBias'] in ['selfBias','cycleBias','lineIntercept']:
                ## Have to save it manually if this step is skipped because of self bias subtraction
                origName = deepcopy(saturation.meta.filename)
                if '_uncal.fits' in origName:
                    outName = origName.replace('_uncal.fits','_superbiasstep.fits')
                else:
                    outName = 'cust_superbiasstep.fits'
                
                outPath = os.path.join(self.output_dir,outName)
                saturation.to_fits(outPath,overwrite=True)
                
                ## try to return filename back to original
                saturation.meta.filename = origName

        # Call using the the output from the previously-run saturation step
        superbias = superbias_step.run(saturation)
        
        ngroups = superbias.meta.exposure.ngroups
        nints = superbias.data.shape[0] ## use the array size because segmented data could have fewer ints
        
        if self.param['custGroupDQfile'] is not None:
            custGroupDQ = fits.getdata(self.param['custGroupDQfile'])
            tiled_custGroup = np.tile(custGroupDQ,[nints,1,1,1])
            superbias.groupdq = (superbias.groupdq | tiled_custGroup)
            
        self.delete_object(saturation,step=superbias_step) ## try to save memory
        
        
        if self.should_i_try_roeba() == True:
            refpix_res = self.run_roeba(superbias)
            
            
            
        else:
            # Instantiate and set parameters
            refpix_step = RefPixStep()
            refpix_step.output_dir = self.output_dir
            if self.param['saveROEBAdiagnostics'] == True:
                refpix_step.save_results = True
            
            refpix_step.side_smoothing_length=self.param['side_smoothing_length']
            refpix_res = refpix_step.run(superbias)
        
            self.delete_object(superbias,step=refpix_step) ## try to save memory
        
        # # Linearity Step   
        # Using the run() method
        linearity_step = LinearityStep()
        
        if self.param['doLincor'] == True:
            linearity_step.skip = False
        elif self.param['doLincor'] == False:
            linearity_step.skip = True
        else:
            raise Exception("Unrecognized doLincor value {}".format(self.param['doLinearity']))
            
        
        linearity = linearity_step.run(refpix_res)
        
        self.delete_object(refpix_res,step=linearity_step)
        
        # # Persistence Step

        # Using the run() method
        #persist_step = PersistenceStep()
        #
        ## skip for now since ref files are zeros
        #persist_step.skip = True
        #
        #persist = persist_step.run(linearity)
        #self.delete_object(linearity) ## try to save memory

        # # Dark current step

        # Using the run() method
        #dark_step = DarkCurrentStep()
        #
        # There was a CRDS error so I'm skipping
        #dark_step.skip = True

        # Call using the persistence instance from the previously-run
        # persistence step
        #dark = dark_step.run(persist)
        
        #self.delete_object(persist)

        ## to save memory, just move on without running a step with skip=True
        dark_result = linearity
        # # Jump Step
        # In[335]:


        # Using the run() method
        jump_step = JumpStep()
        #jump_step.output_dir = output_dir
        #jump_step.save_results = True
        jump_step.rejection_threshold = self.param['jumpRejectionThreshold']
        jump_step.skip = self.param['skipJumpDet']
        
        jump_step.maximum_cores = self.max_cores
        
        jump_step.flag_4_neighbors = self.param['jumpStepFlag4Neighbors']
        
        if self.param['saveJumpStep'] == True:
            jump_step.output_dir = self.output_dir
            jump_step.save_results = True
        else:
            pass
        
        # Call using the dark instance from the previously-run
        # dark current subtraction step
        jump = jump_step.run(dark_result)
        
        self.delete_object(dark_result,step=jump_step)
        
        # # Ramp Fitting

        # In[344]:

        ## Do a simple ramp fit if parameters are set
        if self.do_simple_ramp_fit == True:
            self.simple_ramp_fit(jump,uncal_file)
        elif self.do_simple_ramp_fit == 'LastGroup':
            self.custom_ramp_fit(jump,uncal_file,method='last group')
        elif self.do_simple_ramp_fit == False:
            pass
        else:
            raise Exception("Unrecognized value of do_simple_ramp_fit {}".format(self.do_simple_ramp_fit))

        if self.do_full_ramp_fit == True:
            # Using the run() method
            ramp_fit_step = RampFitStep()
            ramp_fit_step.weighting = self.param['rampFitWeighting']
            
            ramp_fit_step.maximum_cores = self.max_cores

            ramp_fit_step.output_dir = self.output_dir
            ramp_fit_step.save_results = True
            
            if hasattr(ramp_fit_step,'suppress_one_group'):
                ramp_fit_step.suppress_one_group = self.param['suppressOneGroup']
            
            # Let's save the optional outputs, in order
            # to help with visualization later
            #ramp_fit_step.save_opt = True
        

        
            # Call using the dark instance from the previously-run
            # jump step
            ramp_fit0, ramp_fit1 = ramp_fit_step.run(jump)
            
            self.delete_object(ramp_fit0)
            self.delete_object(ramp_fit1)
        
        self.delete_object(jump) ## try to save memory

    def run_jw(self):
        """
        Run the JWST pipeline for all uncal files
        """
        
        startTime = time.time() #Time how long this step takes
        
        for uncal_file in self.all_uncal_files:

            if self.param['pipelinePath'] == 'step-by-step':
                self.run_jwst_step_by_step(uncal_file)
            else:
                self.run_jwst_stage1(uncal_file)
            
    
    
        executionTime = (time.time() - startTime)
        print('Stage 1 Execution Time in Seconds: ' + str(executionTime)) #Time how long this step takes

    def splintegrate(self):
        """
        Split up the rateints files into individual ones
        """
        searchString = self.jwOutSearchString

        filesToSplit = os.path.join(self.param['outputDir'],searchString)
        splintegrate.run_on_multiple(inFiles=filesToSplit,
                                    outDir=self.splitDir,overWrite=True,
                                    detectorName=None,
                                    flipToDet=False,
                                    mirageSeedFile=False)
        
    def do_flat(self):
        """
        Flat field the split up (ie. splintegrated) rateints results
        """
        filesToFlat = os.path.join(self.splitDir,'*.fits')
        quick_ff_divide.quick_ff_divide(filesToFlat)
    
    def temporal_clean(self):
        """
        Do a sigma clipping clean
        """
        filesToClean = os.path.join(self.splitDir,'ff_div','*.fits')
        cleanedPath = os.path.join(self.splitDir,'ff_cleaned')
        temporal_clean.clean_data(searchPath=filesToClean,
                                  savePath=cleanedPath)

    def make_wlCube(self):
        """
        Make a cube of all weak lens images, run PCA analysis
        """
        firstHead_prim = fits.getheader(self.all_uncal_files[0],extname='PRIMARY')
        if firstHead_prim['INSTRUME'] == 'NIRCAM':
            channel = firstHead_prim['CHANNEL']
        else:
            channel = 'N/A'
        
        if channel == 'SHORT':
            cleanedPathSearch = os.path.join(self.splitDir,'ff_cleaned','*.fits')
            make_WL_cube.make_WL_cube(fileSearch=cleanedPathSearch)
        else:
            print("CHANNEL is {}, so not doing WL PCA analysis".format(channel))
        
    def run_all(self):
        self.run_jw()
        self.splintegrate()
        self.do_flat()
        self.temporal_clean()
        self.make_wlCube()
        self.collect_refpix_series()
    
def mean_3axes(dat4D):
    return np.nanmean(np.nanmean(np.nanmean(dat4D,axis=3),axis=2),axis=1)

def mean_2axes(dat3D):
    return np.nanmean(np.nanmean(dat3D,axis=2),axis=1)

def mean_1axis(dat2D):
    return np.nanmean(dat2D,axis=1)

class batch_jtow:
    """ 
    Create several jtow objects to run phot over all of them
    """
    def __init__(self,batchFile):
        self.alreadyLists = {'biasCycle': 1}
        self.general_init(batchFile=batchFile)
    
    def general_init(self,batchFile):
        self.batchFile = batchFile
        self.batchParam = read_yaml(batchFile)
        
        ## Find keys that are lists. These are ones that are being run in batches
        ## However, a few keywords are already lists (like [x,y] coordinates))
        # and we are looking to see if those are lists of lists
        ## the self.alreadyLists dictionary specifies the depth of the list
        ## it could be a list of a list of list
        self.paramLists = []
        self.counts = []
        for oneKey in self.batchParam.keys():
            if oneKey in self.alreadyLists:
                depth = self.alreadyLists[oneKey]
                value = deepcopy(self.batchParam[oneKey])
                ## Make sure the parameter is not None, so we won't be digging
                if value != None:
                    ## dig as far as the depth number to check for a list
                    for oneDepth in np.arange(depth):
                        value = value[0]
                if type(value) == list:
                    self.paramLists.append(oneKey)
                    self.counts.append(len(self.batchParam[oneKey]))
            else:
                if type(self.batchParam[oneKey]) == list:
                    self.paramLists.append(oneKey)
                    self.counts.append(len(self.batchParam[oneKey]))
        if len(self.counts) == 0:
            raise Exception("No lists found to iterate over")
        self.NDictionaries = self.counts[0]
        ## Make sure there are a consistent number of parameters in each list
        if np.all(np.array(self.counts) == self.NDictionaries) == False:
            descrip1 = "Inconsistent parameter counts in {}.".format(self.batchFile)
            descrip2 = "Parameters {} have counts {}".format(self.paramLists,self.counts)
            raise Exception(descrip1+descrip2)
        
        self.paramDicts = []
        for ind in np.arange(self.NDictionaries):
            thisDict = {}
            for oneKey in self.batchParam.keys():
                if oneKey in self.paramLists:
                    thisDict[oneKey] = self.batchParam[oneKey][ind]
                else:
                    thisDict[oneKey] = self.batchParam[oneKey]
            self.paramDicts.append(thisDict)
            
    def print_all_dicts(self):
        print(yaml.dump(self.paramDicts,default_flow_style=False))
    
    def make_jtow_obj(self,directParam):
        """
        Make a photometry pipeline object that will be executed in batch
        """
        return jw(directParam=directParam)
    
    def batch_run(self,method,**kwargs):
        """
        Run any method of the photometry class by name. This will 
        cycle through all parameter lists and run the method
        
        Parameters
        -----------
        method: str
           Photometry method to run in batch mode
        
        **kwargs: keywords or dict
           Arguments to be passed to this method
        
        Returns
        -------
        batch_result: list or None
            A list of results from the photometry method.
            If all results are None, then batch_run returns None
        
        """
        batch_result = []
        for oneDict in self.paramDicts:
            thisJ = self.make_jtow_obj(oneDict)
            print("Working on {} for batch {}".format(method,
                                                      thisJ.output_dir))
            photMethod = getattr(thisJ,method)
            result = photMethod(**kwargs)
            batch_result.append(result)
        if all(v is None for v in batch_result):
            batch_result = None
        
        return batch_result
    
    def run_all(self):
        self.batch_run('run_all')
