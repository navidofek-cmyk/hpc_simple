cmake_minimum_required(VERSION 3.20)
project(cfd_cube_qt CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_AUTOMOC ON)          # run moc on Q_OBJECT classes automatically
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Prefer Qt6 (Ubuntu 24.04 default); fall back to Qt5. Widgets only — no
# QtCharts, no OpenGL, so the GUI renders over X11 forwarding (MobaXterm).
find_package(Qt6 QUIET COMPONENTS Widgets)
if(Qt6_FOUND)
  set(QT Qt6)
else()
  find_package(Qt5 REQUIRED COMPONENTS Widgets)
  set(QT Qt5)
endif()
message(STATUS "Using ${QT} Widgets")

add_executable(cfd_cube_qt
  main.cpp
  MainWindow.cpp  MainWindow.h
  Views.cpp       Views.h
  VtkData.cpp     VtkData.h
  turbo.h)

target_link_libraries(cfd_cube_qt PRIVATE ${QT}::Widgets)
