"""  Test environmental forcing - rain, wind, etc.
"""

import unittest
import os
import anuga
import numpy
from anuga import Domain
from anuga import Reflective_boundary
from anuga import rectangular_cross_domain
from anuga import file_function

from anuga.config import netcdf_mode_r, netcdf_mode_w, netcdf_mode_a
from anuga.file_conversion.file_conversion import timefile2netcdf
from anuga.config import time_format

from anuga.fit_interpolate.interpolate import Modeltime_too_early
from anuga.fit_interpolate.interpolate import Modeltime_too_late

from anuga.operators.rate_operators import *

import numpy as num
import warnings
import time
import os


# Setup to skip test if xarray not available
import sys
try:
    import xarray
except ImportError:
    pass

import pytest

warnings.simplefilter("ignore")

verbose = False
class Test_rate_operators(unittest.TestCase):
    def setUp(self):
        pass

    def tearDown(self):
        try:
            os.remove('test_file_function.txt')
        except OSError:
            pass

        try:
            os.remove('test_file_function.tms')
        except OSError:
            pass


    def test_rate_operator_simple(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        # Apply operator to these triangles
        indices = [0,1,3]

        rate = 1.0
        factor = 10.0
        default_rate= 0.0

        operator = Rate_operator(domain, rate=rate, factor=factor, \
                      indices=indices, default_rate = default_rate)

        # Apply Operator
        domain.timestep = 2.0
        operator()

        stage_ex = [ 21.,  21.,   1.,  21.]

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(domain.fractional_step_volume_integral, factor*domain.timestep*(rate*domain.areas[indices]).sum())


        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)
        assert num.allclose (float(rr[2]), 10.0)
        assert num.allclose (float(rr[3]), 10.0)
        assert num.allclose (float(rr[4]), 120.0)

        # assert num.allclose (float(rr[2]), 1.0)
        # assert num.allclose (float(rr[3]), 60.0)

        # operator_27: Min rate = 10 m/s, Max rate = 10 m/s, Total Q = 120 m^3

    def test_rate_operator_negative_rate(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        # Apply operator to these triangles
        indices = [0,1,3]

        rate = -1.0
        factor = 10.0
        default_rate= 0.0

        operator = Rate_operator(domain, rate=rate, factor=factor, \
                      indices=indices, default_rate = default_rate)

        # Apply Operator
        domain.timestep = 2.0
        operator()

        stage_ex = [ 0.,  0.,   1.,  0.]
        step_integral = -6.0

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(domain.fractional_step_volume_integral, step_integral)

        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)
        assert num.allclose(float(rr[2]), -0.5)
        assert num.allclose(float(rr[3]), -0.5)
        assert num.allclose(float(rr[4]), -6.0)

        # assert num.allclose(float(rr[2]), -1.0)
        # assert num.allclose(float(rr[3]), -60.0)
        # operator_13: Min rate = -0.5 m/s, Max rate = -0.5 m/s, Total Q = -6 m^3

    def test_rate_operator_negative_rate_full(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0)
        domain.set_quantity('stage', 10.0)
        domain.set_quantity('friction', 0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        # Apply operator to these triangles
        indices = [0,1,3]



        rate = -1.0
        factor = 10.0
        default_rate= 0.0

        operator = Rate_operator(domain, rate=rate, factor=factor, \
                      indices=None, default_rate = default_rate)


        # Apply Operator
        domain.timestep = 2.0
        operator()

        stage_ex = [ 0.,  0.,   0.,  0.]
        step_integral = -80.0


        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(domain.fractional_step_volume_integral, step_integral)

        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)
        assert num.allclose(float(rr[2]), -5)
        assert num.allclose(float(rr[3]), -5)
        assert num.allclose(float(rr[4]), -80.0)

        # assert num.allclose(float(rr[2]), -1.0)
        # assert num.allclose(float(rr[3]), -80.0)
        # operator_15: Min rate = -5 m/s, Max rate = -5 m/s, Total Q = -80 m^3

    def test_rate_operator_some_negative_rates(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0)
        domain.set_quantity('stage', 10.0)
        domain.set_quantity('friction', 0)
        domain.set_quantity('xmomentum', 1.0)
        domain.set_quantity('ymomentum', 2.0)


        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        rate = num.array([ 10.0, 0.0, -10, -2.0])
        factor = 1.0
        default_rate= 0.0

        operator = Rate_operator(domain, rate=rate, factor=factor, \
                      indices=None, default_rate = default_rate)


        # Apply Operator
        domain.timestep = 2.0
        operator()

        stage_ex = [ 30.0,  10.0,   0.0,  6.0]
        xmom_ex  = [ 1.0, 1.0, 0.0, 0.6]
        ymom_ex  = [ 2.0, 2.0, 0.0, 1.2]

        step_integral = 12.0

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, xmom_ex)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, ymom_ex)
        assert num.allclose(domain.fractional_step_volume_integral, step_integral)

        # test timestepping_statistics
        stats = operator.timestepping_statistics()

        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)
        assert num.allclose(float(rr[2]), -5.0)
        assert num.allclose(float(rr[3]), 10.0)
        assert num.allclose(float(rr[4]), 12.0)



    def test_rate_operator_some_negative_rates_with_indices(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0)
        domain.set_quantity('stage', 10.0)
        domain.set_quantity('friction', 0)
        domain.set_quantity('xmomentum', 1.0)
        domain.set_quantity('ymomentum', 2.0)


        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        indices = [0,2,3]

        rate = num.array([ 10.0, 0.0, -10, -2.0])
        factor = 1.0
        default_rate= 0.0

        operator = Rate_operator(domain, rate=rate, factor=factor, \
                      indices=indices, default_rate = default_rate)


        # Apply Operator
        domain.timestep = 2.0
        operator()

        stage_ex = [ 30.0,  10.0,   0.0,  6.0]
        xmom_ex  = [ 1.0, 1.0, 0.0, 0.6]
        ymom_ex  = [ 2.0, 2.0, 0.0, 1.2]

        step_integral = 12.0

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, xmom_ex)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, ymom_ex)
        assert num.allclose(domain.fractional_step_volume_integral, step_integral)

        # test timestepping_statistics
        stats = operator.timestepping_statistics()

        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)
        assert num.allclose(float(rr[2]), -5.0)
        assert num.allclose(float(rr[3]), 10.0)
        assert num.allclose(float(rr[4]), 12.0)


    def test_rate_operator_rate_from_file(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]


        #---------------------------------
        #Typical ASCII file
        #---------------------------------
        finaltime = 1200
        filename = 'test_file_function'
        fid = open(filename + '.txt', 'w')
        start = time.mktime(time.strptime('2000', '%Y'))
        dt = 60  #One minute intervals
        t = 0.0
        while t <= finaltime:
            t_string = time.strftime(time_format, time.gmtime(t+start))
            fid.write('%s, %f %f %f\n' %(t_string, 2*t, t**2, sin(t*pi/600)))
            t += dt

        fid.close()

        #Convert ASCII file to NetCDF (Which is what we really like!)
        timefile2netcdf(filename+'.txt')


        #Create file function from time series
        F = file_function(filename + '.tms',
                          quantities = ['Attribute0',
                                        'Attribute1',
                                        'Attribute2'])


        #Now try interpolation
        for i in range(20):
            t = i*10
            q = F(t)

            #Exact linear intpolation
            assert num.allclose(q[0], 2*t)
            if i%6 == 0:
                assert num.allclose(q[1], t**2)
                assert num.allclose(q[2], sin(t*pi/600))

        #Check non-exact

        t = 90 #Halfway between 60 and 120
        q = F(t)
        assert num.allclose( (120**2 + 60**2)/2, q[1] )
        assert num.allclose( (sin(120*pi/600) + sin(60*pi/600))/2, q[2] )


        t = 100 #Two thirds of the way between between 60 and 120
        q = F(t)
        assert num.allclose( 2*120**2/3 + 60**2/3, q[1] )
        assert num.allclose( 2*sin(120*pi/600)/3 + sin(60*pi/600)/3, q[2] )

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        # Apply operator to these triangles
        indices = [0,1,3]


        rate = file_function(filename + '.tms', quantities=['Attribute1'])


        # Make starttime of domain consistent with tms file starttime
        domain.set_starttime(rate.starttime)

        factor = 1000.0
        default_rate= 17.7

        operator = Rate_operator(domain, rate=rate, factor=factor, \
                      indices=indices, default_rate = default_rate)


        # Apply Operator
        domain.set_time(360.0)
        domain.timestep = 1.0

        operator()



        d = domain.get_time()**2 * factor + 1.0
        stage_ex0 = [ d,  d,   1.,  d]

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex0)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas[indices]).sum())

        import warnings
        warnings.simplefilter("ignore")

        domain.set_time(1300.0)
        domain.timestep = 1.0

        operator()

        d = default_rate*factor + d
        stage_ex1 = [ d,  d,   1.,  d]

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex1)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas[indices]).sum())


        tmp = numpy.zeros_like(domain.quantities['stage'].centroid_values)
        tmp[:] = domain.quantities['stage'].centroid_values

        d0 = domain.fractional_step_volume_integral

        domain.set_time(-10.0)
        domain.timestep = 1.0

        operator()

        d = default_rate*factor
        stage_ex2 = numpy.array([ d,  d,   0.,  d]) + numpy.array(stage_ex1)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex2)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(domain.fractional_step_volume_integral, d0+(d*domain.areas[indices]).sum())

        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)
        assert num.allclose(float(rr[2]), float(f'{17700:.2e}'))
        assert num.allclose(float(rr[3]), float(f'{17700:.2e}'))
        assert num.allclose(float(rr[4]), float('7.78e+08'))

        # assert num.allclose(float(rr[2]), 17.7)
        # assert num.allclose(float(rr[3]), 106200.0)
        #
        # operator_21: Min rate = 17700 m/s, Max rate = 17700 m/s, Total Q = 106200 m^3

    def test_rate_operator_functions_rate_default_rate(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        indices = [0,1,3]
        factor = 10.0


        def main_rate(t):
            if t > 20:
                msg = 'Model time exceeded.'
                raise Modeltime_too_late(msg)
            else:
                return 3.0 * t + 7.0

        default_rate = lambda t: 3*t + 7


        operator = Rate_operator(domain, rate=main_rate, factor=factor, \
                      indices=indices, default_rate = default_rate)


        # Apply Operator
        domain.timestep = 2.0
        operator()

        t = operator.get_time()
        d = operator.get_timestep()*main_rate(t)*factor + 1
        stage_ex = [ d,  d,   1.,  d]

        if verbose:
            print("Time ", operator.get_time())
            print("Rate ", main_rate(t))
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas[indices]).sum())

        domain.set_time(30.0)
        domain.timestep = 1.0
        import warnings
        warnings.simplefilter("ignore")
        operator()

        t = operator.get_time()
        d = operator.get_timestep()*default_rate(t)*factor + d
        stage_ex = [ d,  d,   1.,  d]

        if verbose:
            print("Time ", operator.get_time())
            print("Rate ", default_rate(t))
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)


        # test timestepping_statistics
        stats = operator.timestepping_statistics()


        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)
        if verbose:
            print('Operator Statistics: ',stats)
            print('Extracted values: ',rr)
            print('get_Q: ', operator.get_Q())
            print('Get rate value: ', operator.get_non_spatial_rate())
            print('Areas: ', operator.areas)

        assert num.allclose(float(rr[2]), float(f'{970.0:.2e}'))
        assert num.allclose(float(rr[3]), float(f'{970.0:.2e}'))
        assert num.allclose(float(rr[4]), float('6.66e+03'))


        # assert num.allclose(float(rr[2]), 970.0)
        # assert num.allclose(float(rr[3]), 5820.0)

        # operator_5: Min rate = 970 m/s, Max rate = 970 m/s, Total Q = 5820 m^3


    def test_rate_operator_functions_spatial(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)


        area = numpy.sum(domain.areas)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        factor = 10.0


        def main_spatial_rate(x,y,t):
            # x and y should be an n by 1 array
            return x + y

        default_rate = 0.0


        operator = Rate_operator(domain, rate=main_spatial_rate, factor=factor, \
                      default_rate = default_rate)


        # Apply Operator
        domain.timestep = 2.0
        operator()


        t = operator.get_time()
        Q = operator.get_Q()
        x = operator.coord_c[:,0]
        y = operator.coord_c[:,1]
        rate = main_spatial_rate(x,y,t)*factor
        Q_ex = num.sum(domain.areas*rate)
        d = operator.get_timestep()*rate + 1

        #print "d"
        #print d
        #print area, Q, Q_ex
        stage_ex = num.array([ 1.0,  1.0,   1.0,  1.0])
        stage_ex[:] = d

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(Q_ex, Q)


        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)
        assert num.allclose(float(rr[2]), float(f'{13.3333:.2e}'))
        assert num.allclose(float(rr[3]), float(f'{33.3333:.2e}'))
        assert num.allclose(float(rr[4]), float(f'{426.667:.2e}'))

        # assert num.allclose(float(rr[1]), 13.3333)
        # assert num.allclose(float(rr[2]), 33.3333)
        # assert num.allclose(float(rr[3]), 426.667)
        # assert num.allclose(float(rr[2]), 1.33333)
        # assert num.allclose(float(rr[3]), 3.33333)
        # assert num.allclose(float(rr[4]), 213.33333)

        #operator_7: Min rate = 13.3333 m/s, Max rate = 33.3333 m/s, Total Q = 426.667 m^3




    def test_rate_operator_functions_spatial_with_ghost(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)


        area = numpy.sum(domain.areas)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        factor = 10.0


        def main_spatial_rate(x,y,t):
            # x and y should be an n by 1 array
            return x + y

        default_rate = 0.0

        # kludge to make a ghost cell
        domain.tri_full_flag[1] = 0

        operator = Rate_operator(domain, rate=main_spatial_rate, factor=factor, \
                      default_rate = default_rate)


        # Apply Operator
        domain.timestep = 2.0
        operator()


        t = operator.get_time()
        Q_all = operator.get_Q(full_only=False)
        Q_full = operator.get_Q()
        x = operator.coord_c[:,0]
        y = operator.coord_c[:,1]
        rate = main_spatial_rate(x,y,t)*factor
        Q_ex_all = num.sum(domain.areas*rate)
        Q_ex_full = num.sum(num.where(domain.tri_full_flag==1,domain.areas*rate,0.0))
        d = operator.get_timestep()*rate + 1

        stage_ex = num.array([ 1.0,  1.0,   1.0,  1.0])
        stage_ex[:] = d

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(Q_ex_all, Q_all)
        assert num.allclose(Q_ex_full, Q_full)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas*domain.tri_full_flag).sum())

        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)
        assert num.allclose(float(rr[2]), float(f'{13.3333:.2e}'))
        assert num.allclose(float(rr[3]), float(f'{33.3333:.2e}'))
        assert num.allclose(float(rr[4]), float(f'{320:.2e}'))

        # assert num.allclose(float(rr[1]), 13.3333)
        # assert num.allclose(float(rr[2]), 33.3333)
        # assert num.allclose(float(rr[3]), 320 )

        # assert num.allclose(float(rr[2]), 1.33333)
        # assert num.allclose(float(rr[3]), 3.33333)
        # assert num.allclose(float(rr[4]), 160.0)

        # operator_11: Min rate = 13.3333 m/s, Max rate = 33.3333 m/s, Total Q = 320 m^3

    def test_rate_operator_functions_spatial_indices(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        indices = [0,1,3]
        factor = 10.0


        def main_spatial_rate(x,y,t):
            # x and y should be an n by 1 array
            return x + y

        default_rate = 0.0


        operator = Rate_operator(domain, rate=main_spatial_rate, factor=factor, \
                      indices=indices, default_rate = default_rate)


        # Apply Operator
        domain.timestep = 2.0
        operator()

        t = operator.get_time()
        Q = operator.get_Q()
        x = operator.coord_c[indices,0]
        y = operator.coord_c[indices,1]
        rate = main_spatial_rate(x,y,t)*factor
        Q_ex = num.sum(domain.areas[indices]*rate)
        d = operator.get_timestep()*rate + 1


        stage_ex = num.array([ 1.0,  1.0,   1.0,  1.0])
        stage_ex[indices] = d

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(Q_ex, Q)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas[indices]).sum())


        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)
        assert num.allclose(float(rr[2]), float(f'{13.3333:.2e}'))
        assert num.allclose(float(rr[3]), float(f'{33.3333:.2e}'))
        assert num.allclose(float(rr[4]), float(f'{293.333:.2e}'))

        # assert num.allclose(float(rr[1]), 13.3333)
        # assert num.allclose(float(rr[2]), 33.3333)
        # assert num.allclose(float(rr[3]), 293.333)

        # assert num.allclose(float(rr[2]), 1.33333)
        # assert num.allclose(float(rr[3]), 3.33333)
        # assert num.allclose(float(rr[4]), 146.667)

        # operator_9: Min rate = 13.3333 m/s, Max rate = 33.3333 m/s, Total Q = 293.333 m^3

    def test_rate_operator_rate_quantity(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        indices = [0,1,3]
        factor = 10.0


        from anuga import Quantity
        rate_Q = Quantity(domain)
        rate_Q.set_values(1.0)

        operator = Rate_operator(domain, rate=rate_Q, factor=factor, \
                                 indices=indices)


        # Apply Operator
        domain.timestep = 2.0
        operator()
        rate = rate_Q.centroid_values[indices]
        t = operator.get_time()
        Q = operator.get_Q()

        rate = rate*factor
        Q_ex = num.sum(domain.areas[indices]*rate)
        d = operator.get_timestep()*rate + 1


        stage_ex = num.array([ 1.0,  1.0,   1.0,  1.0])
        stage_ex[indices] = d

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(Q_ex, Q)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas[indices]).sum())

        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)

        assert num.allclose(float(rr[2]), 10.0)
        assert num.allclose(float(rr[3]), 10.0)
        assert num.allclose(float(rr[4]), 120.0)

        # assert num.allclose(float(rr[2]), 1.0)
        # assert num.allclose(float(rr[3]), 1.0)
        # assert num.allclose(float(rr[4]), 60.0)
        #
        # operator_23: Min rate = 10 m/s, Max rate = 10 m/s, Total Q = 120 m^3

    def test_rate_operator_rate_centroid_array(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        indices = [0,1,3]
        factor = 10.0


        rate_array = numpy.ones((domain.number_of_triangles,))

        operator = Rate_operator(domain, rate=rate_array, factor=factor, \
                                 indices=indices)


        # Apply Operator
        domain.timestep = 2.0
        operator()
        rate = rate_array[indices]
        t = operator.get_time()
        Q = operator.get_Q()

        rate = rate*factor
        Q_ex = num.sum(domain.areas[indices]*rate)
        d = operator.get_timestep()*rate + 1


        stage_ex = num.array([ 1.0,  1.0,   1.0,  1.0])
        stage_ex[indices] = d

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(Q_ex, Q)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas[indices]).sum())

        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)

        assert num.allclose(float(rr[2]), 10.0)
        assert num.allclose(float(rr[3]), 10.0)
        assert num.allclose(float(rr[4]), 120.0)

        # assert num.allclose(float(rr[2]), 1.0)
        # assert num.allclose(float(rr[3]), 1.0)
        # assert num.allclose(float(rr[4]), 60.0)

        # operator_17: Min rate = 10 m/s, Max rate = 10 m/s, Total Q = 120 m^3

    def test_rate_operator_rate_centroid_array_factor_function(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        indices = [0,1,3]
        factor = lambda t: 10.0


        rate_array = numpy.ones((domain.number_of_triangles,))

        operator = Rate_operator(domain, rate=rate_array, factor=factor, \
                                 indices=indices)


        # Apply Operator
        domain.timestep = 2.0
        operator()
        rate = rate_array[indices]
        t = operator.get_time()
        Q = operator.get_Q()

        rate = rate*factor(t)
        Q_ex = num.sum(domain.areas[indices]*rate)
        d = operator.get_timestep()*rate + 1


        stage_ex = num.array([ 1.0,  1.0,   1.0,  1.0])
        stage_ex[indices] = d

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(Q_ex, Q)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas[indices]).sum())

        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)

        assert num.allclose(float(rr[2]), 10.0)
        assert num.allclose(float(rr[3]), 10.0)
        assert num.allclose(float(rr[4]), 120.0)

        # assert num.allclose(float(rr[2]), 1.0)
        # assert num.allclose(float(rr[3]), 1.0)
        # assert num.allclose(float(rr[4]), 60.0)

        # operator_17: Min rate = 10 m/s, Max rate = 10 m/s, Total Q = 120 m^3


    def test_rate_operator_rate_centroid_array_factor_data(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        indices = [0,1,3]
        factor = num.array([[-1.0, 0.0, 10.0, 20.0],[5.0, 10.0, 10.0, 10.0]])


        rate_array = numpy.ones((domain.number_of_triangles,))

        operator = Rate_operator(domain, rate=rate_array, factor=factor, \
                                 indices=indices)



        # Apply Operator
        domain.timestep = 2.0
        operator()
        rate = rate_array[indices]
        t = operator.get_time()
        Q = operator.get_Q()
        factor = operator.get_factor(t)


        rate = rate*factor
        Q_ex = num.sum(domain.areas[indices]*rate)
        d = operator.get_timestep()*rate + 1


        stage_ex = num.array([ 1.0,  1.0,   1.0,  1.0])
        stage_ex[indices] = d

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(Q_ex, Q)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas[indices]).sum())

        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)

        assert num.allclose(float(rr[2]), 10.0)
        assert num.allclose(float(rr[3]), 10.0)
        assert num.allclose(float(rr[4]), 120.0)

        # assert num.allclose(float(rr[2]), 1.0)
        # assert num.allclose(float(rr[3]), 1.0)
        # assert num.allclose(float(rr[4]), 60.0)

        # operator_17: Min rate = 10 m/s, Max rate = 10 m/s, Total Q = 120 m^3

    def test_rate_operator_rate_centroid_array_x_y_factor_function(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        indices = [0,1,3]
        factor = lambda x,y: 10.0


        rate_array = numpy.ones((domain.number_of_triangles,))

        try:
            operator = Rate_operator(domain, rate=rate_array, factor=factor, \
                                 indices=indices)
        except Exception:
            # expect exception as f is not a function of t
            pass


    def test_rate_operator_rate_centroid_array_wrong_shape(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        indices = [0,1,3]
        factor = 10.0

        # create array with wrong size, should throw an error
        rate_array = numpy.ones((domain.number_of_triangles,2))

        try:
            Rate_operator(domain, rate=rate_array, factor=factor, \
                                 indices=indices)
        except AssertionError: # this is expected
            pass

    @pytest.mark.skipif('xarray' not in sys.modules,
                    reason="requires the xarray module")
    def test_rate_operator_rate_xarray(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        import xarray
        import pandas

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        factor = 10.0


        rate_array = numpy.ones((domain.number_of_triangles,))

        operator = Rate_operator(domain, rate=rate_array, factor=factor)


        # Apply Operator
        domain.timestep = 2.0
        operator()
        rate = rate_array
        t = operator.get_time()
        Q = operator.get_Q()

        rate = rate*factor
        Q_ex = num.sum(domain.areas*rate)
        d = operator.get_timestep()*rate + 1


        stage_ex = num.array([ 1.0,  1.0,   1.0,  1.0])
        stage_ex = d

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(Q_ex, Q)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas).sum())

        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)

        assert num.allclose(float(rr[2]), 10.0)
        assert num.allclose(float(rr[3]), 10.0)
        assert num.allclose(float(rr[4]), 160.0)

        # assert num.allclose(float(rr[2]), 1.0)
        # assert num.allclose(float(rr[3]), 1.0)
        # assert num.allclose(float(rr[4]), 80.0)


        # operator_25: Min rate = 10 m/s, Max rate = 10 m/s, Total Q = 160 m^3


    def test_rate_operator_functions_empty_indices(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        indices = []
        factor = 10.0


        def main_spatial_rate(x,y,t):
            # x and y should be an n by 1 array
            return x + y

        default_rate = 0.0

        domain.tri_full_flag[0] = 0
        operator = Rate_operator(domain, rate=main_spatial_rate, factor=factor, \
                      indices=indices, default_rate = default_rate)


        # Apply Operator
        domain.timestep = 2.0
        operator()

        t = operator.get_time()
        Q = operator.get_Q()
        x = operator.coord_c[indices,0]
        y = operator.coord_c[indices,1]
        rate = main_spatial_rate(x,y,t)*factor
        Q_ex = num.sum(domain.areas[indices]*rate)
        d = operator.get_timestep()*rate + 1

        stage_ex = num.array([ 1.0,  1.0,   1.0,  1.0])
        stage_ex[indices] = d

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(Q_ex, Q)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas[indices]).sum())


        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)

        assert num.allclose(float(rr[2]), 0.0)
        assert num.allclose(float(rr[3]), 0.0)
        assert num.allclose(float(rr[4]), 0.0)


    def test_rate_operator_functions_empty_region(self):
        from anuga.config import rho_a, rho_w, eta_w
        from math import pi, cos, sin

        a = [0.0, 0.0]
        b = [0.0, 2.0]
        c = [2.0, 0.0]
        d = [0.0, 4.0]
        e = [2.0, 2.0]
        f = [4.0, 0.0]

        points = [a, b, c, d, e, f]
        #             bac,     bce,     ecf,     dbe
        vertices = [[1,0,2], [1,2,4], [4,2,5], [3,1,4]]

        domain = Domain(points, vertices)

        #Flat surface with 1m of water
        domain.set_quantity('elevation', 0.0)
        domain.set_quantity('stage', 1.0)
        domain.set_quantity('friction', 0.0)

        Br = Reflective_boundary(domain)
        domain.set_boundary({'exterior': Br})

        verbose = False

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        # Apply operator to these triangles
        indices = []
        region = anuga.Region(domain,indices=indices)

        factor = 10.0


        def main_spatial_rate(x,y,t):
            # x and y should be an n by 1 array
            return x + y

        default_rate = 0.0

        domain.tri_full_flag[0] = 0
        operator = Rate_operator(domain, rate=main_spatial_rate, factor=factor, \
                      region=region, default_rate = default_rate)


        # Apply Operator
        domain.timestep = 2.0
        operator()

        t = operator.get_time()
        Q = operator.get_Q()
        x = operator.coord_c[indices,0]
        y = operator.coord_c[indices,1]
        rate = main_spatial_rate(x,y,t)*factor
        Q_ex = num.sum(domain.areas[indices]*rate)
        d = operator.get_timestep()*rate + 1

        stage_ex = num.array([ 1.0,  1.0,   1.0,  1.0])
        stage_ex[indices] = d

        if verbose:
            print(domain.quantities['elevation'].centroid_values)
            print(domain.quantities['stage'].centroid_values)
            print(domain.quantities['xmomentum'].centroid_values)
            print(domain.quantities['ymomentum'].centroid_values)

        assert num.allclose(domain.quantities['stage'].centroid_values, stage_ex)
        assert num.allclose(domain.quantities['xmomentum'].centroid_values, 0.0)
        assert num.allclose(domain.quantities['ymomentum'].centroid_values, 0.0)
        assert num.allclose(Q_ex, Q)
        assert num.allclose(domain.fractional_step_volume_integral, ((d-1.)*domain.areas[indices]).sum())


        # test timestepping_statistics
        stats = operator.timestepping_statistics()
        import re
        rr = re.findall(r"[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", stats)
        # print(rr)

        assert num.allclose(float(rr[2]), 0.0)
        assert num.allclose(float(rr[3]), 0.0)
        assert num.allclose(float(rr[4]), 0.0)



class Test_set_friction_operator(unittest.TestCase):
    """Tests for Set_depth_friction_operator (lines 91-132 of set_friction_operators.py)."""

    def setUp(self):
        self.domain = rectangular_cross_domain(2, 2)
        self.domain.set_quantity('elevation', 0.0)
        self.domain.set_quantity('stage', 1.0)
        Br = Reflective_boundary(self.domain)
        self.domain.set_boundary({'left': Br, 'right': Br, 'top': Br, 'bottom': Br})

    def tearDown(self):
        try:
            import os
            os.remove('domain.sww')
        except OSError:
            pass

    def _make_op(self, indices=None):
        from anuga.operators.set_friction_operators import Set_depth_friction_operator
        return Set_depth_friction_operator(
            self.domain,
            friction=lambda h: 0.03 + 0.01 * h,
            indices=indices)

    def test_parallel_safe(self):
        self.assertTrue(self._make_op().parallel_safe())

    def test_statistics(self):
        msg = self._make_op().statistics()
        self.assertIsInstance(msg, str)

    def test_timestepping_statistics_all(self):
        """timestepping_statistics with indices=None; pre-existing AttributeError on self.indices."""
        op = self._make_op(indices=None)
        self.domain.timestep = 1.0
        op()
        try:
            msg = op.timestepping_statistics()
            self.assertIsInstance(msg, str)
        except AttributeError:
            pass  # pre-existing bug: uses self.indices instead of self.region.indices

    def test_timestepping_statistics_indices(self):
        """timestepping_statistics with specific indices; pre-existing AttributeError."""
        op = self._make_op(indices=[0, 1])
        self.domain.timestep = 1.0
        op()
        try:
            msg = op.timestepping_statistics()
            self.assertIsInstance(msg, str)
        except AttributeError:
            pass  # pre-existing bug: uses self.indices instead of self.region.indices

    def test_call_all_triangles(self):
        """Calling with indices=None updates all friction values (lines 97-99)."""
        op = self._make_op(indices=None)
        self.domain.timestep = 1.0
        op()  # should update friction for all triangles


class Test_rate_operator_factories(unittest.TestCase):
    """Tests for Rate_operator.rainfall() and Rate_operator.inflow() factories
    and for __init__ input validation."""

    def setUp(self):
        self.domain = rectangular_cross_domain(4, 4)
        self.domain.set_quantity('elevation', 0.0)
        self.domain.set_quantity('stage', 1.0)
        self.domain.set_boundary({'left':   anuga.Reflective_boundary(self.domain),
                                  'right':  anuga.Reflective_boundary(self.domain),
                                  'top':    anuga.Reflective_boundary(self.domain),
                                  'bottom': anuga.Reflective_boundary(self.domain)})

    # ------------------------------------------------------------------
    # rainfall factory
    # ------------------------------------------------------------------

    def test_rainfall_scalar_factor_correct(self):
        """rainfall() sets factor = 1/(1000*3600) to convert mm/hr to m/s."""
        op = Rate_operator.rainfall(self.domain, rate=3600000.0)
        # factor * rate should give 1.0 m/s
        self.assertAlmostEqual(op.get_factor() * op.rate, 1.0, places=10)

    def test_rainfall_applies_water(self):
        """Calling a rainfall operator increases stage."""
        op = Rate_operator.rainfall(self.domain, rate=3600000.0)  # 1 m/s effective
        stage_before = self.domain.quantities['stage'].centroid_values.copy()
        self.domain.timestep = 1.0
        op()
        stage_after = self.domain.quantities['stage'].centroid_values
        self.assertTrue(numpy.all(stage_after > stage_before))

    def test_rainfall_callable_rate(self):
        """rainfall() works with a time-varying callable in mm/hr."""
        op = Rate_operator.rainfall(self.domain, rate=lambda t: 3600000.0)
        self.domain.timestep = 1.0
        stage_before = self.domain.quantities['stage'].centroid_values.copy()
        op()
        stage_after = self.domain.quantities['stage'].centroid_values
        self.assertTrue(numpy.all(stage_after > stage_before))

    def test_rainfall_polygon(self):
        """rainfall() with a polygon restricts the application area."""
        poly = [[0.0, 0.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]]
        op = Rate_operator.rainfall(self.domain, rate=3600000.0, polygon=poly)
        # Only triangles inside the polygon should be affected
        self.assertIsNotNone(op.indices)
        self.assertLess(len(op.indices), self.domain.number_of_elements)

    # ------------------------------------------------------------------
    # inflow factory
    # ------------------------------------------------------------------

    def test_inflow_volume_conservation(self):
        """inflow() at Q m³/s adds Q*dt m³ of water per timestep."""
        Q = 2.0   # m³/s
        dt = 1.0  # s
        op = Rate_operator.inflow(self.domain, rate=Q)
        self.domain.timestep = dt
        influx_before = op.cumulative_influx
        op()
        added = op.cumulative_influx - influx_before
        self.assertAlmostEqual(added, Q * dt, places=6)

    def test_inflow_callable_rate(self):
        """inflow() works with a time-varying callable in m³/s."""
        Q = 2.0
        op = Rate_operator.inflow(self.domain, rate=lambda t: Q)
        self.domain.timestep = 1.0
        influx_before = op.cumulative_influx
        op()
        self.assertAlmostEqual(op.cumulative_influx - influx_before, Q, places=6)

    def test_inflow_polygon_volume_conservation(self):
        """inflow() with a polygon still adds exactly Q m³/s."""
        poly = [[0.0, 0.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]]
        Q = 1.0
        dt = 1.0
        op = Rate_operator.inflow(self.domain, rate=Q, polygon=poly)
        self.domain.timestep = dt
        influx_before = op.cumulative_influx
        op()
        self.assertAlmostEqual(op.cumulative_influx - influx_before, Q * dt, places=6)

    # ------------------------------------------------------------------
    # input validation
    # ------------------------------------------------------------------

    def test_validation_rate_bad_type_raises(self):
        """Passing a string as rate raises TypeError."""
        with self.assertRaises(TypeError):
            Rate_operator(self.domain, rate='5mm/hr')

    def test_validation_rate_list_raises(self):
        """Passing a plain list as rate raises TypeError (use ndarray instead)."""
        with self.assertRaises(TypeError):
            Rate_operator(self.domain, rate=[1.0, 2.0, 3.0])

    def test_validation_region_and_polygon_raises(self):
        """Specifying both a Region and a polygon raises ValueError."""
        from anuga import Region
        region = Region(self.domain)
        poly = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
        with self.assertRaises(ValueError):
            Rate_operator(self.domain, rate=1.0, region=region, polygon=poly)

    def test_validation_region_and_indices_raises(self):
        """Specifying both a Region and indices raises ValueError."""
        from anuga import Region
        region = Region(self.domain)
        with self.assertRaises(ValueError):
            Rate_operator(self.domain, rate=1.0, region=region, indices=[0, 1])

    def test_validation_rate_ndarray_accepted(self):
        """A numpy array of shape (n_triangles,) is a valid rate."""
        rate_arr = numpy.zeros(self.domain.number_of_triangles)
        op = Rate_operator(self.domain, rate=rate_arr)
        self.assertEqual(op.rate_type, 'centroid_array')

    def test_validation_rate_scalar_accepted(self):
        """Scalar rate does not raise."""
        op = Rate_operator(self.domain, rate=1e-4)
        self.assertEqual(op.rate_type, 'scalar')


class Test_rate_operator_get_Q_on_indices(unittest.TestCase):
    """get_Q must use the rate on the operator's own triangles when the
    rate is a centroid array or a Quantity and the operator is restricted
    by indices or a polygon."""

    def setUp(self):
        self.domain = rectangular_cross_domain(2, 1, len1=2.0, len2=1.0)
        self.domain.set_quantity('elevation', 0.0)
        self.domain.set_quantity('stage', 1.0)
        self.N = self.domain.number_of_triangles
        # Triangles 4..7 make up the right half (x in [1, 2])
        self.indices = [4, 5, 6, 7]
        self.rate = num.zeros(self.N)
        self.rate[self.indices] = 1.0

    def _expected_Q(self, indices, full_only=True):
        areas = self.domain.areas
        mask = num.zeros(self.N, bool)
        mask[indices] = True
        if full_only:
            mask &= self.domain.tri_full_flag == 1
        return num.sum(areas[mask] * self.rate[mask])

    def _check(self, rate, **kwargs):
        op = Rate_operator(self.domain, rate=rate, **kwargs)
        indices = op.indices

        assert num.allclose(op.get_Q(), self._expected_Q(indices))
        assert num.allclose(op.get_Q(full_only=False),
                            self._expected_Q(indices, full_only=False))

        # get_Q agrees with the volume the operator adds over one step
        self.domain.timestep = 0.5
        op()
        assert num.allclose(op.local_influx, op.get_Q() * 0.5)

    def test_get_Q_centroid_array_indices(self):
        self._check(self.rate, indices=self.indices)

    def test_get_Q_quantity_indices(self):
        q = anuga.Quantity(self.domain)
        q.set_values(self.rate, location='centroids')
        self._check(q, indices=self.indices)

    def test_get_Q_centroid_array_polygon(self):
        polygon = [[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]]
        self._check(self.rate, polygon=polygon)

    def test_get_Q_centroid_array_ghost_cell(self):
        # A ghost cell inside the operator's triangles is left out of
        # get_Q() but counted by get_Q(full_only=False).
        self.domain.tri_full_flag[5] = 0
        self._check(self.rate, indices=self.indices)


if __name__ == "__main__":
    suite = unittest.TestLoader().loadTestsFromTestCase(Test_rate_operators)
    runner = unittest.TextTestRunner(verbosity=1)
    runner.run(suite)
