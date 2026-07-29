import math
import matplotlib.pyplot as plt
from scipy import optimize
from scipy import integrate


#initial data
M=2e30 #масса Солнца в кг
m=555   # масса аппарат в кг

a_u=150e9 #астрономическая единица в метрах
G=6.67430e-11 #м3·с−2·кг−1
c=299792458 #скорость света м/с

e=0.88 #сплуснутость орбиты
T=88*24*3600  #период спутника


E=-m*(math.pi*G*M/2/T)**(2/3)
L=((e**2-1)*(G*M)**2*m**3/(2*E))**0.5
E0=E+m*c**2

#Generak relativity

R=6.9551e8 #радиус Солнца в метрах примерно 
r_g=2*G*M/c**2

#нахождение r_min и r_max


def find_root(r):
    return (E0/(m*c**2))**2-(1-r_g/r)*(1+(L/(m*c*r))**2)  #первое слагаемое поделил на второе, иначе большие числа
#нахождение r_min
r_initial=G*m*M/(2*abs(E))*(1-e)
sol=optimize.root(find_root,r_initial,method='lm',options={'xtol':1e-15,'ftol':1e-20,'maxiter': 200000})
r_min=sol.x[0]
print(r_min)

#нахождение r_max
r_initial=G*m*M/(2*abs(E))*(1+e)
sol=optimize.root(find_root,r_initial,method='lm',options={'xtol':1e-15,'ftol':1e-20,'maxiter': 200000})
r_max=sol.x[0]
print(r_max)
print(find_root(r_min), find_root(r_max))


def k2(x):
    r=0.5*x*(r_max-r_min)+0.5*(r_max+r_min)
    return (1-x**2)**0.5*(E0/(m*c**3))/(1-r_g/r)/((E0/(m*c**2))**2-(1-r_g/r)*(1+(L/(m*c*r))**2))**0.5


def f(x):
    r=0.5*x*(r_max-r_min)+0.5*(r_max+r_min)
    return (1-x**2)**0.5*(L/(m*c*r**2))/((E0/(m*c**2))**2-(1-r_g/r)*(1+(L/(m*c*r))**2))**0.5

#Применяем метод квадратур Гаусса-Чебышева
r=[]
step_phi=[]
#t=[]
N=110 #примерно столько интервалов шагаем на одном полуобороте
K=7 #число полуоборотов
r.append(r_max)  #r_max
step_phi.append(0)  #начальная фаза
#t.append(0)
for i in range(1,K*N+1):
    r.append(0)
    step_phi.append(0)
    #t.append(0)

q=1
for j in range(1,K+1):
    if j % 2 !=0:
        for i in range(1,N+1):
            r[q]=0.5*math.cos((i-0.5)*math.pi/N)*(r_max-r_min)+0.5*(r_max+r_min)
            support_seq_1 = [f(math.cos((l-0.5)*math.pi/N)) for l in range (1, i+1)]
            integ=0.5*(r_max-r_min)*math.pi/N*sum(support_seq_1)
            support_seq_1.clear()
            step_phi[q]=integ+step_phi[(j-1)*N]
            q=q+1
    if j % 2 ==0:
        for i in range(N,0,-1):
            r[q]=0.5*math.cos((i-0.5)*math.pi/N)*(r_max-r_min)+0.5*(r_max+r_min)
            support_seq_2 = [f(math.cos((l-0.5)*math.pi/N)) for l in range (N, i-1,-1)]
            integ=0.5*(r_max-r_min)*math.pi/N*sum(support_seq_2)
            support_seq_2.clear()
            step_phi[q]=integ+step_phi[(j-1)*N]
            q=q+1

print((step_phi[len(step_phi)-1]-K*math.pi)) # сравниваем число K*пи и которое получается из численного интегрирования

print(3*math.pi*r_g/(0.5*r_min+0.5*r_max)/(1-e**2)*K/2) #отличие от 2*pi за один оборот, то что дает теория для НЕвращающейся звезды, но она приближенная

plt.plot(step_phi,r, 'r',linewidth=1)
plt.minorticks_on()
plt.xlabel(u'$\phi $ ',fontsize=19)
plt.ylabel(u'$r [m]$',fontsize=19) 
plt.tick_params(direction='in',length=6, width=1,bottom=1, top=1, left=1, right=1,labelsize=16)
plt.tick_params(which='minor',direction='in',length=3, width=1,bottom=1, top=1, left=1, right=1)
#plt.legend()
plt.show()

r.clear()
step_phi.clear()

