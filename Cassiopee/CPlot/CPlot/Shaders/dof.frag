// Depth of field shader (post shader)
#version 150 compatibility

uniform sampler2D FrameBuffer;
uniform sampler2D depthMap;

uniform float focalDepth; // DOF: position de la focale
uniform float radius; // DOF: taille du rayon de blur 
uniform float ext; // DOF: extension du blur

uniform int toneMapping; // TONE: type de tone mapping
uniform float gamma; // TONE: gamma correction
uniform float whiteBalance; // TONE: white balance (exposure before tone mapping)

uniform float sobelThreshold; // SOBEL: threshold for sobel

uniform float sharpenCoeff; // SHARPEN: coeff

uniform float ssaoRadius; // SSAO: radius for evaluation

// internes
const vec2 poisson[8] = vec2[8](
  vec2( 0.0, 0.0),
  vec2( 0.527837,-0.08586),
  vec2(-0.040088, 0.536087),
  vec2(-0.670445,-0.179949),
  vec2(-0.419418,-0.616039),
  vec2( 0.440453,-0.639399),
  vec2(-0.757088, 0.349334),
  vec2( 0.574619, 0.685879)
);
vec2 pixelSizeHigh;
const vec4 sobelColor = vec4(0.0, 0.0, 0.0, 1.0);

vec4 dof(vec2 coords)
{
  // pas de blur au point focal
  // puis lineaire avant et apres sur dist en depth
  float dist = 0.02/(2.0*radius);
  float invDist = 1.0/dist;
  vec2 maxCoC = vec2(radius, 2.0*radius);

  float centerDepth = texture2D(depthMap, coords).r;
  centerDepth = (centerDepth - focalDepth)*invDist;
  centerDepth = pow(centerDepth, ext + 0.0001);
  centerDepth = clamp(centerDepth, -1.0, 1.0);
  centerDepth = centerDepth*0.5 + 0.5;

  float discRadius = abs(centerDepth*maxCoC.y - maxCoC.x);
  if (discRadius < 1e-5) return texture2D(FrameBuffer, coords);

  vec2 stepSize = pixelSizeHigh*discRadius;
  vec4 finalColor = vec4(0.0);
  float finalBlur = 0.0;

  for (int i = 0; i < 8; ++i)
  {
    vec2 coordHigh = coords + stepSize*poisson[i];
    vec4 tapHigh = texture2D(FrameBuffer, coordHigh);
    float blurHigh = texture2D(depthMap, coordHigh).r;
    blurHigh = (blurHigh - focalDepth)*invDist;
    blurHigh = clamp(blurHigh, -1.0, 1.0);
    blurHigh = blurHigh*0.5 + 0.5;
    float tapBlur = abs(blurHigh*2.0 - 1.0);
    float blur = (blurHigh >= centerDepth) ? 1.0 : tapBlur;
    finalColor += tapHigh*blur;
    finalBlur += blur;
  }

  return finalColor/max(finalBlur, 1e-6);
}

vec4 sobel(vec2 coords)
{
  float dx = pixelSizeHigh.x;
  float dy = pixelSizeHigh.y;

  vec4 tl = texture2D(FrameBuffer, vec2(coords.x - dx, coords.y - dy));
  vec4 tc = texture2D(FrameBuffer, vec2(coords.x     , coords.y - dy));
  vec4 tr = texture2D(FrameBuffer, vec2(coords.x + dx, coords.y - dy));
  vec4 ml = texture2D(FrameBuffer, vec2(coords.x - dx, coords.y     ));
  vec4 mr = texture2D(FrameBuffer, vec2(coords.x + dx, coords.y     ));
  vec4 bl = texture2D(FrameBuffer, vec2(coords.x - dx, coords.y + dy));
  vec4 bc = texture2D(FrameBuffer, vec2(coords.x     , coords.y + dy));
  vec4 br = texture2D(FrameBuffer, vec2(coords.x + dx, coords.y + dy));

  vec4 he = (tr + 2.0*mr + br) - (tl + 2.0*ml + bl);
  vec4 ve = (bl + 2.0*bc + br) - (tl + 2.0*tc + tr);

  vec3 e = sqrt(he.rgb*he.rgb + ve.rgb*ve.rgb);

  return vec4(e, 1.0);
}

// Narkowicz 2015, "ACES Filmic Tone Mapping Curve"
vec3 acesCurve(vec3 x)
{
  const float a = 2.51;
  const float b = 0.03;
  const float c = 2.43;
  const float d = 0.59;
  const float e = 0.14;
  return clamp((x * (a * x + b)) / (x * (c * x + d) + e), 0.0, 1.0);
}

// white balance: exposure applied before the curve, white point = whiteBalance
// so that white (1,1,1) maps to white (1,1,1)
vec3 aces(vec3 x, float wb)
{
  float w = max(wb, 1e-3);
  float white = max(acesCurve(vec3(w)).r, 1e-6);
  return clamp(acesCurve(x * w) / white, 0.0, 1.0);
}

// Filmic Tonemapping Operators http://filmicworlds.com/blog/filmic-tonemapping-operators/
vec3 filmicCurve(vec3 x)
{
  vec3 X = max(vec3(0.0), x - 0.004);
  vec3 result = (X * (6.2 * X + 0.5)) / (X * (6.2 * X + 1.7) + 0.06);
  return pow(result, vec3(2.2));
}

// white balance: exposure applied before the curve, white point = whiteBalance
// so that white (1,1,1) maps to white (1,1,1)
vec3 filmic(vec3 x, float wb)
{
  float w = max(wb, 1e-3);
  float white = max(filmicCurve(vec3(w)).r, 1e-6);
  return clamp(filmicCurve(x * w) / white, 0.0, 1.0);
}

// Uchimura 2017, "HDR theory and practice"
vec3 uchimura(vec3 x, float P, float a, float m, float l, float c, float b) 
{
  float l0 = ((P - m) * l) / a;
  float S0 = m + l0;
  float S1 = m + a * l0;
  float CP = -a / (P - S1);

  vec3 w0 = 1.0 - smoothstep(0.0, m, x);
  vec3 w2 = step(m + l0, x);
  vec3 w1 = 1.0 - w0 - w2;

  vec3 T = m * pow(x / m, vec3(c)) + b;
  vec3 S = P - (P - S1) * exp(CP * (x - S0));
  vec3 L = m + a * (x - m);

  return T * w0 + L * w1 + S * w2;
}

// white balance: exposure applied before the curve, white point = whiteBalance
// so that white (1,1,1) maps to white (1,1,1)
vec3 uchimura(vec3 x, float wb)
{
  const float P = 1.0;  // max display brightness
  const float a = 1.0;  // contrast
  const float m = 0.22; // linear section start
  const float l = 0.4;  // linear section length
  const float c = 1.33; // black
  const float b = 0.0;  // pedestal

  float w = max(wb, 1e-3);
  float white = max(uchimura(vec3(w), P, a, m, l, c, b).r, 1e-6);
  return clamp(uchimura(x * w, P, a, m, l, c, b) / white, 0.0, 1.0);
}

// on doit compter les voisins dont le depth est plus petit
float ssao(vec2 coords)
{
  float cdepth = texture2D(depthMap, coords).r; // current fragment depth
  vec2 stepSize = pixelSizeHigh*radius;
  float occlusion = 0.0;

  for (int i = 0; i < 8; ++i)
  {
    vec2 coordHigh = coords + stepSize*poisson[i];
    float depth = texture2D(depthMap, coordHigh).r;
    if (depth < cdepth) occlusion += 1.0;
  }

  return occlusion*0.125;
}

// sharpen
vec3 sharpen(vec2 coords, float coeff) 
{
  float dx = pixelSizeHigh.x;
  float dy = pixelSizeHigh.y;
  vec3 sum = vec3(0.0);
  sum += -coeff * texture2D(FrameBuffer, coords + vec2(-dx, 0.0)).rgb;
  sum += -coeff * texture2D(FrameBuffer, coords + vec2(0.0, -dy)).rgb;
  sum += (1.0 + 4.0*coeff) * texture2D(FrameBuffer, coords).rgb;
  sum += -coeff * texture2D(FrameBuffer, coords + vec2(0.0, dy)).rgb;
  sum += -coeff * texture2D(FrameBuffer, coords + vec2(dx, 0.0)).rgb;
  return sum;
}

//=====
void main()
{
  pixelSizeHigh = 1.0/textureSize(FrameBuffer, 0);

  vec2 coords = gl_TexCoord[0].xy;
  vec4 color1, color;

  // dof pass
  if (radius > 0.0) color1 = dof(coords);
  else color1 = texture2D(FrameBuffer, coords);

  // sobel pass
  if (sobelThreshold > 0.0)
  {
    vec4 color2 = sobel(coords);
    float ct = max(color2.r, max(color2.g, color2.b));
    if (ct > sobelThreshold) color = sobelColor;
    else color = mix(color1, 1.0 - color2, 0.3); // pastel colors
  }
  else color = color1;

  vec4 res = color;

  // sharpen
  if (sharpenCoeff > 0.0)
  {
    res.rgb = sharpen(coords, sharpenCoeff);
  }

  // ssao
  if (ssaoRadius > 0.0)
  {
    float occlusion = ssao(coords);
    res.rgb = (1.0 - occlusion)*res.rgb;
  }

  // tone pass
  float invGamma = 1.0/gamma;
  if (toneMapping == 0) // pure gamma correction
  {
    if (gamma != 1.0) res.rgb = pow(res.rgb, vec3(invGamma));
  }
  else if (toneMapping == 1) // ACES
  {
    res.rgb = aces(res.rgb, whiteBalance);
    if (gamma != 1.0) res.rgb = pow(res.rgb, vec3(invGamma));
  }
  else if (toneMapping == 2) // Filmic
  {
    res.rgb = filmic(res.rgb, whiteBalance);
    if (gamma != 1.0) res.rgb = pow(res.rgb, vec3(invGamma));
  }
  else if (toneMapping == 3) // Uchimura
  {
    res.rgb = uchimura(res.rgb, whiteBalance);
    if (gamma != 1.0) res.rgb = pow(res.rgb, vec3(invGamma));
  }

  gl_FragColor = res;
}
