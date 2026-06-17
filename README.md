# Autocorrelation_OH_water

Liquid water molecules form a hydrogen-bonded network characterized by continuous breaking and reformation due to thermal fluctuations. These dynamics are intrinsically linked to both the translational and rotational motion of the molecules. To quantify these processes in our molecular dynamics (MD) simulations, we analyze the orientational time correlation function (OTCF), C2​(t), of the \ceO−H bond:
C2​(t)=⟨P2​(u(0)⋅u(0))⟩⟨P2​(u(0)⋅u(t))⟩​

where P2​(x) is the second-rank Legendre polynomial defined as:
P2​(x)=23x2−1​

In this expression, u(t) represents the unit vector along the \ceO−H bond axis at time t. The dot product u(0)⋅u(t)=cosθ(t) defines the cosine of the angle between the bond vector at the initial time 0 and time t.

