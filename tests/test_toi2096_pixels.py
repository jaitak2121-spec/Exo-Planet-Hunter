import numpy as np

from science.multiplanet.toi2096_pixels import event_images, peak


def test_known_off_target_loss_and_flat_neighbor():
    t=np.arange(0,4,2/1440)
    model=dict(coefficients=[.5,1.,0.,0.],frequency=0.)
    inside=abs((t-.5+.5)%1-.5)<.05
    flux=np.full((len(t),3,3),100.)
    flux[inside,2,1]-=2.
    images=event_images(t,flux,model,.1,0)
    assert len(images)==4
    stack=np.median(images,axis=0)
    assert peak(stack,np.ones((3,3),bool))==[1,2]
    assert stack[2,1]==2.
    assert peak(stack,np.eye(3,dtype=bool)) is None
