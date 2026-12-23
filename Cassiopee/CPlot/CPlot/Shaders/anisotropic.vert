//
// Anisotropic light (brushed metal)
//
#version 400 compatibility
out V2F_OUT
{
  vec4 position;
  vec4 mv_position;
  vec4 mvp_position;
  vec4 view_normal;
  vec4 nrm_view_normal;
  vec4 color;
  vec4 vdata1, vdata2, vdata3, vdata4;
} v2f_out;

out V2CT_OUT
{
  vec4 position;
  vec4 color;
  ivec4 data_comp; // Raconte si vdata1,2,3 ou 4 est utilise
  vec4 vdata1, vdata2, vdata3, vdata4;
} v2ct_out;
uniform float Scale;

void main(void) 
{
  //MCposition = vec3(gl_Vertex) * Scale;
  v2f_out.vdata1 = gl_Vertex * Scale;
  // Brush direction in model space, transformed to view space
  vec3 t = normalize(gl_NormalMatrix * vec3(0.,1.,0.));
  v2f_out.view_normal = vec4(gl_NormalMatrix * gl_Normal,0.);

  // Normalize the view normal, guarding against degenerate (zero) normals
  // that occur at collapsed mesh points (e.g. sphere poles).
  vec3 vn = v2f_out.view_normal.xyz;
  float vn2 = dot(vn, vn);
  vec3 n = vn2 > 1.e-12 ? vn * inversesqrt(vn2) : vec3(0., 0., 1.);
  v2f_out.nrm_view_normal = vec4(n, 0.);

  // tangent = t - dot(t,normal)*normal; // strand dir
  vec3 tangent = t - dot(t, n) * n;
  if (dot(tangent, tangent) < 1.e-12)
  {
    // brush direction parallel to the normal: use another direction
    vec3 t2 = normalize(gl_NormalMatrix * vec3(0.,0.,1.));
    tangent = t2 - dot(t2, n) * n;
  }
  v2f_out.vdata2 = normalize(vec4(tangent, 0.));

  v2f_out.mv_position = gl_ModelViewMatrix * gl_Vertex;
  v2f_out.vdata3 = gl_LightSource[0].position - v2f_out.mv_position;
  v2f_out.position = gl_Vertex;
  v2f_out.color = gl_Color;

  v2ct_out.position = gl_Vertex;
  v2ct_out.color = gl_Color;
  v2ct_out.data_comp= ivec4(1,1,1,0);
  v2ct_out.vdata1 = v2f_out.vdata1;
  v2ct_out.vdata2 = v2f_out.vdata2;
  v2ct_out.vdata3 = v2f_out.vdata3;

  gl_Position = ftransform();
}
