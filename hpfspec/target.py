import barycorrpy
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import configparser
import os
from astroquery.mast import Catalogs
from astropy.time import Time
from urllib.request import Request, urlopen
from urllib.parse import urlencode
import tempfile
from . import bary
DIRNAME = '' #os.path.dirname(__file__)
PATH_TARGETS = os.path.join(DIRNAME,'targets')

class Target(object):
    """
    Simple target class. Capable of querying SIMBAD. Can calculate barycentric corrections.

    EXAMPLE:
        H = HPFSpectrum(fitsfiles[1])
        H.plot_order(14,deblazed=True)
        T = Target('G 9-40')
        T.calc_barycentric_velocity(H.jd_midpoint,'McDonald Observatory')
        T = Target('G 9-40')
    """

    def __init__(self,name,config_folder=PATH_TARGETS):
        self.config_folder = config_folder
        self.config_filename = self.config_folder + os.sep + name + '.config'
        if name=='Teegarden':
            name = "Teegarden's star"
        self.name = name
        try:
            self.data = self.from_file()
        except Exception as e:
            print(e,'File does not exist!')
            if 'TIC' in name:
                print('Querying TIC for data')
                self.data = self.query_tic(name)
            elif 'TOI' in name:
                print('Querying TOI list for data')
                self.data = self.query_toi(name)
            else:
                print('Querying SIMBAD for data')
                try:
                    self.data, self.warning = barycorrpy.utils.get_stellar_data(name)
                except:
                    barycorrpy.utils.Simbad.server = 'simbad.harvard.edu'
                    self.data = self.query_tic(name)
            self.to_file(self.data)
        self.ra = self.data['ra']
        self.dec = self.data['dec']
        self.pmra = self.data['pmra']
        self.pmdec = self.data['pmdec']
        self.px = self.data['px']
        self.epoch = self.data['epoch']
        if (self.data['rv'] is None) | (self.data['rv'] == np.nan):
            self.rv = 0.
        else:
            self.rv = self.data['rv']/1000.

    def query_tic(self,ticname):
        """
        Query the TESS Input Catalog for data
        """
        name = ticname.replace('-',' ').replace('_',' ')
        df = Catalogs.query_object(name, radius=0.0003, catalog="TIC").to_pandas()[0:1]
        data = {}
        data['ra'] = df.ra.values[0]
        data['dec'] = df.dec.values[0]
        data['pmra'] = df.pmRA.values[0]
        data['pmdec'] = df.pmDEC.values[0]
        data['px'] = df.plx.values[0]
        data['epoch'] = Time(2015.5, format = 'decimalyear').jd if (df.loc[0,'PMflag'] == 'gaia2') else 2451545.0
        data['rv'] = 0.
        return data

    def query_toi(self,toiname):
        """
        Query the TESS Object of Interest Catalog for data
        """
        name = toiname.replace('-',' ').replace('_',' ')
        try:
            toicat = pd.read_csv('https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=pipe',sep='|',comment='#')
        except:
            url = 'https://exoplanetarchive.ipac.caltech.edu/cgi-bin/IceTable/nph-iceTblDownload'
            post_fields = {'workspace': '2026.10.22_13.37.55_3562103/TblView/2026.10.22_13.46.20_3603973',
                           'useTimestamp': '1',
                           'table': '/exodata/vmexoweb2/ExoTables/TOI.tbl',
                           'format': 'CSV',
                           'user': '',
                           'label': '',
                           'columns': 'all',
                           'rows': 'all',
                           'mission': 'ExoplanetArchive',
                           'noErrors': 'true'}
            request = Request(url, urlencode(post_fields).encode())
            with tempfile.NamedTemporaryFile(mode='w') as f:
                csv_data = urlopen(request).read().decode()
                f.write(csv_data)
                f.flush()
                toicat = pd.read_csv(f.name,sep=',',comment='#')
            toicat['TIC ID'] = toicat['tid'].values
            toicat['TOI'] = toicat['toi'].values        
        toicat = toicat[np.isin(toicat.TOI.values.astype(int),[int(name.split()[-1])])].reset_index(drop=True)
        df = Catalogs.query_object('TIC {:0.0f}'.format(toicat.loc[0,'TIC ID']), radius=0.0003, catalog="TIC").to_pandas()[0:1]
        data = {}
        data['ra'] = df.ra.values[0]
        data['dec'] = df.dec.values[0]
        data['pmra'] = df.pmRA.values[0]
        data['pmdec'] = df.pmDEC.values[0]
        data['px'] = df.plx.values[0]
        data['epoch'] = Time(2015.5, format = 'decimalyear').jd if (df.loc[0,'PMflag'] == 'gaia2') else 2451545.0
        data['rv'] = 0.
        return data

    def from_file(self):
        print('Reading from file {}'.format(self.config_filename))
        #if os.path.exists(self.config_filename):
        config = configparser.ConfigParser()
        config.read(self.config_filename)
        data = dict(config.items('targetinfo'))
        for key in data.keys():
            data[key] = float(data[key])
        return data

    def to_file(self,data):
        print('Saving to file {}'.format(self.config_filename))
        config = configparser.ConfigParser()
        config.add_section('targetinfo')
        for key in data.keys():
            config.set('targetinfo',key,str(data[key]))
            print(key,data[key])
        with open(self.config_filename,'w') as f:
            config.write(f)
        print('Done')

    def calc_barycentric_velocity(self,jdtime,obsname='McDonald Observatory'):
        """
        OUTPUT:
            BJD_TDB
            berv in km/s

        EXAMPLE:
            bjd, berv = bary.bjdbrv(H.jd_midpoint,T.ra,T.dec,obsname='McDonald Observatory',
                           pmra=T.pmra,pmdec=T.pmdec,rv=T.rv,parallax=T.px,epoch=T.epoch)
        """
        bjd, berv = bary.bjdbrv(jdtime,self.ra,self.dec,obsname=obsname,
                                pmra=self.pmra,pmdec=self.pmdec,rv=self.rv,parallax=self.px,epoch=self.epoch)
        return bjd, berv/1000.

    def __repr__(self):
        return "{}, ra={:0.4f}, dec={:0.4f}, pmra={}, pmdec={}, rv={:0.4f}, px={:0.4f}, epoch={}".format(self.name,
                                            self.ra,self.dec,self.pmra,self.pmdec,self.rv,self.px,self.epoch)

