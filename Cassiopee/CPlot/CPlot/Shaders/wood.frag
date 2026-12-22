//
// Wood shader
//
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

uniform float bump;
uniform sampler3D Noise;
uniform int shadow;
uniform sampler2D ShadowMap;

uniform vec3  LightWoodColor;
uniform vec3  DarkWoodColor;
uniform float RingFreq;
uniform float LightGrains;
uniform float DarkGrains;
uniform float GrainThreshold;
uniform vec3  NoiseScale;
uniform float Noisiness;
uniform float GrainScale;

// light is on?
uniform int lightOn;

// Triangle wave in [0,1] from a ring distance
float woodRing(float d)
{
  float f = fract(d);
  return min(2.0*f, 2.0 - 2.0*f);
}

// Ring value at a noise-displaced position
float woodRingAt(vec3 p)
{
  return woodRing(sqrt(p.x*p.x + p.z*p.z));
}

void main()
{
  vec3 MCposition = v2f_out.vdata1.xyz;
  vec3 Nv = v2f_out.view_normal.xyz;
  vec3 P  = v2f_out.mv_position.xyz;
  vec4 initColor = v2f_out.color;
  vec4 vertex = v2f_out.position;
  // Wood color: rings perturbed by noise
  vec3 noisevec = texture3D(Noise, MCposition*NoiseScale).xyz * Noisiness;
  vec3 location = MCposition + noisevec;
  float dist = sqrt(location.x*location.x + location.z*location.z) * RingFreq;
  float r = woodRing(dist + noisevec.x + noisevec.y + noisevec.z);
  vec3 color = mix(LightWoodColor, DarkWoodColor, r);

  // Wood grains
  r = fract((MCposition.x + MCposition.z) * GrainScale + 0.5);
  float grain = noisevec.z * r;
  if (r < GrainThreshold) color += LightWoodColor * LightGrains * grain;
  else color -= LightWoodColor * DarkGrains * grain;

  vec3 N = normalize(Nv);
  vec3 L = normalize(gl_LightSource[0].position.xyz - P);
  vec4 col;
  float dotNL = 0.;

  // Phong
  if (lightOn == 1)
  {
    vec3 E = normalize(-P);

    // bump: finite difference of the ring function
    if (bump != 0.)
    {
      vec3 nvec = texture3D(Noise, MCposition).xyz;
      float r0 = woodRingAt(MCposition + nvec);
      vec3 p = MCposition + vec3(0.001, 0., 0.);
      float nx = woodRingAt(p + texture3D(Noise, p).xyz) - r0;
      p = MCposition + vec3(0., 0.001, 0.);
      float ny = woodRingAt(p + texture3D(Noise, p).xyz) - r0;
      p = MCposition + vec3(0., 0., 0.001);
      float nz = woodRingAt(p + texture3D(Noise, p).xyz) - r0;
      N += bump*5.*gl_NormalMatrix * vec3(nx, ny, nz);
    }
    N = normalize(N);

    dotNL = dot(N, L);
    if (dotNL < 0.) { N = -N; dotNL = -dotNL; }
    vec3 R = normalize(-reflect(L, N));
    vec4 Iamb = gl_LightSource[0].ambient;
    vec4 Idiff = gl_LightSource[0].diffuse * max(dotNL, 0.0);
    vec4 Ispec = gl_LightSource[0].specular * pow(max(dot(R, E), 0.0), 0.1*gl_FrontMaterial.shininess);

    col = vec4(color, initColor.a);
    col = clamp(Iamb + col*Idiff + Ispec, 0., 1.);
  }
  else
  {
    col = vec4(color, initColor.a);
  }

  float shadowValue = 1.;
  if (shadow > 0)
  {
    // Coords -> texCoords
    vec4 ShadowCoord = gl_TextureMatrix[0] * vertex;
    vec4 shadowCoordinateW = ShadowCoord / ShadowCoord.w;

    // Used to lower moire pattern and self-shadowing
    float dotNLs = (lightOn == 1) ? dotNL : dot(N, L);
    shadowCoordinateW.z -= (abs(dotNLs) + 0.1)*0.00001;

    float s = shadowCoordinateW.s;
    float t = shadowCoordinateW.t;
    if (ShadowCoord.w > 0.0 && s > 0.001 && s < 0.999 && t > 0.001 && t < 0.999)
    {
      // Z buffer du point dans la texture rendu du pt de vue de la lumiere
      float distanceFromLight = texture2D(ShadowMap, shadowCoordinateW.st).r;
      if (distanceFromLight < shadowCoordinateW.z - 0.001) shadowValue = 0.5;
      else if (distanceFromLight >= shadowCoordinateW.z) shadowValue = 1.;
      else shadowValue = 500.*distanceFromLight - 499.*shadowCoordinateW.z;
    }
  }

  gl_FragColor = shadowValue * col;
  gl_FragColor.a = initColor.a;
}
