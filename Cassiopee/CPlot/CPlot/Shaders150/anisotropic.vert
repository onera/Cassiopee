//
// Anisotropic light (brushed metal)
//
#version 150 compatibility

varying vec3 MCposition;
varying vec4 color;
varying vec3 normal;
varying vec3 tangent;
varying vec3 light;
varying vec3 eye;
varying vec4 vertex;
uniform float Scale;

void main(void) 
{
  MCposition = vec3(gl_Vertex) * Scale;
  // Brush direction in model space, transformed to view space
  vec3 t = normalize(gl_NormalMatrix * vec3(0.,1.,0.));

  // Normalize the view normal, guarding against degenerate (zero) normals
  // that occur at collapsed mesh points (e.g. sphere poles).
  vec3 vn = gl_NormalMatrix * gl_Normal;
  float vn2 = dot(vn, vn);
  vec3 n = vn2 > 1.e-12 ? vn * inversesqrt(vn2) : vec3(0., 0., 1.);
  normal = n;

  // tangent = t - dot(t,normal)*normal; // strand dir
  vec3 tangent0 = t - dot(t, n) * n;
  if (dot(tangent0, tangent0) < 1.e-12)
  {
    // brush direction parallel to the normal: use another direction
    vec3 t2 = normalize(gl_NormalMatrix * vec3(0.,0.,1.));
    tangent0 = t2 - dot(t2, n) * n;
  }
  tangent = normalize(tangent0);
    
  vec3 P = vec3(gl_ModelViewMatrix * gl_Vertex);
  vec3 lightPosition = gl_LightSource[0].position.xyz;
  light = lightPosition - P;
  eye = -P;
  vertex = gl_Vertex;
  color = gl_Color;
  gl_Position = ftransform();
}
