/*
    Phong (two sides)
*/
#version 400 compatibility

in V2F_OUT
{
  vec4 position;
  vec4 mv_position;
  vec4 mvp_position;
  vec4 view_normal;
  vec4 nrm_view_normal;
  vec4 color;
  vec4 vdata1, vdata2, vdata3, vdata4;
} v2f_out;

void main (void)
{ 
  vec3 P = v2f_out.mv_position.xyz;
  vec3 N = normalize(v2f_out.view_normal.xyz);
  vec3 E = normalize(-P);
  vec3 L = normalize(gl_LightSource[0].position.xyz - P);
  float dotNL = dot(N, L);
  if (dotNL < 0.) { N = -N; dotNL = -dotNL; }

  vec3 R = normalize(-reflect(L, N));
  vec4 Iamb = gl_LightSource[0].ambient;
  vec4 Idiff = gl_LightSource[0].diffuse * dotNL;
  vec4 Ispec = gl_LightSource[0].specular * pow(max(dot(R, E), 0.0), 0.25*gl_FrontMaterial.shininess);
  vec3 col = Iamb.rgb + v2f_out.color.rgb * Idiff.rgb + Ispec.rgb;

  gl_FragColor = vec4(clamp(col, 0., 1.), v2f_out.color.a);
}
