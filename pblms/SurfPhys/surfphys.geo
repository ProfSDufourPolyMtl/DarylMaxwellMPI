hair = 0.75;
hcu  = 0.05;
h    = hcu/2;
Point(1) = {-hair-hcu/2, -.25, 0, h};
Point(2) = { hair+hcu/2, -.25, 0, h};

Line(1) = {1, 2};
Extrude {0, hair, 0} {
  Line{1};
}
Extrude {0, hcu, 0} {
  Line{2};
}
Extrude {0, hair, 0} {
  Line{6};
}
Extrude {0, 0, 1} {
  Surface{5, 9, 13};
}
