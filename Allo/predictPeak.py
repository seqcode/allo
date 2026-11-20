#!/usr/bin/env python
#Lexi Morrissey, Mahony Lab @ Pennsylvania State University
#Contains method for predicting whether area should receive multimapped reads via pre-trained CNN in Allo.

import os
import absl.logging
absl.logging.set_verbosity(absl.logging.ERROR)
import contextlib, io
import logging
os.environ['TF_CPP_MIN_LOG_LEVEL'] = '3'
os.environ["TF_ENABLE_ONEDNN_OPTS"] = "0"  #turns off the oneDNN message
import tensorflow as tf
tf.get_logger().setLevel(logging.ERROR)
from tensorflow import keras
from tensorflow.keras.models import load_model, Model
import os
tf.config.run_functions_eagerly(False)
import math
import sys
import numpy as np

def predictNN(counts, winSize, model):
    pic = np.zeros((100, 100), float)
    if sum(counts) == 0:
        pred = model.predict(pic.reshape(-1,100,100))
        return pred[0][0]
    binSize = math.floor(winSize/100)
    binTotal = math.floor(winSize/binSize)
    binned = []
    #Binning
    for i in range (0,binTotal):
        position = i*binSize
        if i == binTotal-1:
            binned.append(np.sum(counts[position:len(counts)]))
        else:
            binned.append(np.sum(counts[position:position+binSize]))
  
    binned = np.asarray(binned)
    spread = np.ptp(binned)
    if spread == 0:
        #Flat profile carries no shape information, so draw it along the bottom row
        binned = np.zeros(len(binned), dtype=int)
    else:
        binned = (99*(binned - np.min(binned))/spread).astype(int)
    for i in range(0,len(binned)):
        pic[binned[i],i] = 1
    try:
        #pred = model(pic.reshape(-1,100,100), training=False)
        pred = model.predict(pic.reshape(-1,100,100))
        #return pred.numpy()[0][0]
        return pred[0][0]

    except:
        print("Could not predict with Tensorflow model :( This version of Allo was written with Tensorflow version 2.17", flush=True)
        sys.exit(0)
