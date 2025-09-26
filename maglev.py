############################################
#this program aims to control a magnetic ball via a closed loop control circuit


### Setup of the optical distance sensor, the pwm controller, and the current sensor
import time
from VL53L1X import VL53L1X
from Adafruit_PCA9685 import PCA9685
import board
import busio
from adafruit_ina260 import INA260, AveragingCount, ConversionTime
import control
import numpy as np

#set dt of the control loop in sec
dt=9/1000

#Start by setting up the PWM parameters for the raspberry pi
pwm_hz = 500 #set the frequency of the pwm signal to 999Hz

#setup the i2c bus
i2c=busio.I2C(board.SCL,board.SDA)

#Create INA object
ina = INA260(i2c, address=0x41)

#Set averaging mode
ina.averaging_count = AveragingCount.COUNT_64   #4 samples averaged 

#Set conversion times
ina.current_conversion_time = ConversionTime.TIME_140_us
ina.voltage_conversion_time = ConversionTime.TIME_140_us

#Intialize the PCA Driver
pwm = PCA9685(address=0x40, busnum=1)
pwm.set_pwm_freq(pwm_hz)
channel = 0 #set the pwm channel for the z axis magnet to 0

def set_duty_cycle(channel,percent):
    if percent < 0 or percent > 100:
        raise ValueError("Duty cycle must be between 0 and 100")
    steps = min(round((percent / 100.0)* 4095),4095) # convert percent to step based bit
    pwm.set_pwm(channel,0, steps)


def initialize_sensor():
    #initialize and configure the VL53L1X sensor
    sensor = VL53L1X(i2c_address=0x29)
    sensor.open()
    sensor.set_distance_mode(1) #1 short mode (up to 1.3 meters), 1 medium (up to 3 meters) and 2 (up to 4 meters)
    sensor.set_timing_budget(6000)
    sensor.set_inter_measurement_period(9)
    sensor.start_ranging(0) #start continuous ranging mode (1 for default mode)
    return sensor

def read_distance(sensor):
    # read the current distance measurement from the sensor
    distance = sensor.get_distance()
    return distance


### Physical Parameters of the system

m = 1.1/1000 # mass
lmax = .133  #.1413 # distance in m
g = 9.81 # gravity constant
equilibrium_distance = 115 # selected somewhat arbitrarily (mm)

#force created by magnet given by F=c*(i^k)/((L-x)^l)
#current output given by i=.937*pwm%^2.1386

#below are the fitted parameters of the above equation from collected test data
c=1.8665e-4 # coupling constant
k=.523 # coefficient on current power
l=1.314 # coefficient on distance
b=2.1386 # coefficient on pwm%
i_max=.93 #amps


x0=equilibrium_distance/1000 # chosen equilibrium distance in (m)
i0=((m*g/c)*(lmax-x0)**(l))**(1/k) #chose equilibrium current

pwm0=(i0/i_max)**(1/b)

### System State Space Modellingc

A=np.array([[0,1],[((l*(i0**k)*c)/m)/((lmax-x0)**(l+1)),0]]) # okay to leave as i0 instead of substituting in the pwm control equation because this poriton does not get linearized
B=np.array([[0],[(c*(i_max**k)*k*b/(m*(lmax-x0)**l)*pwm0**(k*b-1))]]) #substituted in i_max*pwm^b for i because we need to linearize around PWM as that is ourt control, not i0
C=np.array([[1,0]])
D=np.array([[0]])
Q_lqr=np.array([[6,0],[0,50000]])
R_lqr=np.array([[1]])

K, So, E =control.lqr(A,B,Q_lqr,R_lqr)
Acl=(A-B@K)
sysCL=control.ss(Acl,B,C,D)

#Kalman Filter Parameters
Ad = np.eye(2) + A * dt
Bd = B * dt
Cd = C
Q = np.diag([4e-3, 2e-0])  # Process noise covariance
R = np.array([4.6e-5])     # Measurement noise covariance
P = np.diag([1e0,1e0])        # Initial estimate covariance
x_hat = np.array([[0.0], [0.0]])  # Initial state estimate
z_filtered=x0
z_history=[]
x_hat_history=[]
i_history=[]
i_c_history=[]


def main():
    global P, x_hat,z_filtered, K, Ad, Cd, R, Q
    print("Initializing the system...")
    sensor = initialize_sensor()

    try:
        while True:
            z = read_distance(sensor) / 1000 +.001 # Measured distance in meters
            alpha=.975
            z_filtered=alpha*z+(1-alpha)*z_filtered
            y = np.array([[z_filtered - x0]])  # Measurement residual
            

            # === KALMAN: Predict Step ===
            x_hat = Ad @ x_hat
            P = Ad @ P @ Ad.T + Q

            # === KALMAN: Update Step ===
            S = Cd @ P @ Cd.T + R
            Kk = P @ Cd.T @ np.linalg.inv(S)
            x_hat = x_hat + Kk @ (y - Cd @ x_hat)
            P = (np.eye(2) - Kk @ Cd) @ P

            # === CONTROL: Compute input from estimated state ===
            dpwm = -K@x_hat
            dpwm = dpwm.item()
            pwm_cmd = pwm0 + dpwm
            pwm_cmd=max(0,pwm_cmd)

            i_c=i_max*pwm_cmd**b

            #delta_i = -K @ x_hat
            #delta_i = delta_i.item()
            #i_c=i0+delta_i
            #dpwm=delta_i*G
            #pwm_cmd=pwm0+dpwm
            
            if (lmax - (x_hat[0, 0] + x0)) <= 0:
                #print("WARNING: position too close to lmax, skipping iteration")
                pwm_cmd=0
                continue

            if i_c <= 0:
                duty_cycle = 0
            else:
                
                duty_cycle = float(np.clip(pwm_cmd, 0, 100))
            
            set_duty_cycle(0, duty_cycle)
            print(duty_cycle)

            z_history.append(z_filtered)
            x_hat_history.append(x_hat)
            i_monitor=ina.current
            i_history.append(i_monitor)
            i_c_history.append(i_c)
            #print(f"Estimated current: {i_c:.3f} A")
            #print(f"Estimated position: {(x_hat[0,0] + x0) * 1000:.2f} mm")
            #print(f"Raw sensor: {z * 1000:.2f} mm")
            #print("Current: {:.2f} mA".format(ina.current))

            #print(f"Loop duration:{time.time() - t0:.4f}s")
            #time.sleep(dt)
            #print("K=",K)
            #print("A=" ,A)
            #print("B=",B)

    except KeyboardInterrupt:
        with open("z_history.txt","w") as f:
            f.write(f"z actual(m), z estimated (m), i actual (A), i estimated (m)\n")
            for z, x_hat, i_monitor, i_c in zip(z_history, x_hat_history, i_history, i_c_history):
                f.write(f"{z:.6f},{(x_hat[0,0]+x0):.6f},{i_monitor:.6f},{i_c:.6f}\n")

        print("Program interrupted. Stopping sensor, turning off PWM")
        sensor.stop_ranging()
        sensor.close()
        set_duty_cycle(0, 0)

if __name__ == "__main__":
    main()