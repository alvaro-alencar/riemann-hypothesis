# Etapa 128 — Sanduíche espectral global e obstrução uniforme às misturas convexas

14/12/2026. HEAD inicial 8e65f79e7c9decef37aa6abaf14c1cfa8d265c6d (127), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 38,88,90,95,124–127. Dois ganhos: (i) majorante e minorante EXATAS de banda finita para toda a classe rugosa de paridade par, inclusive fatores repetidos, sem a restrição de cardinalidade central da 127; (ii) obstrução bilateral para TODA mistura convexa escalar dos dois regularizadores da 127, inclusive a média que cancela a área. Não é uma melhoria da ordem absoluta T^-2 da 124, nem demonstra Legendre.

## 1. Bracket exato e produto multiplicativo

H=2n+1, L=log n, W=30v²(1-v)² na janela aberta, v=(t-n²)/H. Para qualquer t nessa janela com lambda(t)=1, escreva t=prod p_i^e_i, a_i=log p_i/L e x_d=log(t/d²)/L. Não há quadrado na janela aberta; pelo menos um expoente é ímpar e o número de expoentes ímpares é par, portanto >=2. Assim sum_d lambda(d)=0 e sum_d lambda(d)x_d=0 (complementação), e A/L=sum_d lambda(d)(x_d)_+.

Use K=K_k, phi, B, h^+, h^- da 126–127, k>=2 fixo. Ponha h^0=(h^++h^-)/2, g=(h^+-h^-)/2. De 127,
 
    g(x) = [B(s)-sB'(s)]/(2T)
         = (1/(2T)) integral_s^infinito y K(y)dy >=0, s=T|x|.

Temos h^0-g<=x_+<=h^0+g. A multiplicação por lambda(d) inverte as desigualdades quando lambda(d)=-1. Defina A^0=L sum_d lambda(d) h^0(x_d), G=L sum_d g(x_d). Então

    A^lo=A^0-G <= A <= A^0+G=A^up.                      (1)

De fato cada limite seleciona h^+ ou h^- conforme o sinal do divisor, não conforme o sinal desconhecido de A. A mesma faixa contém A^+ e A^- da 127 e qualquer mistura convexa destas. A distância entre limites é exatamente 2G. (1) é algébrica para TODO t par não quadrado, não requer rugosidade, liberdade de quadrados ou RH.

A representação compacta é nova para a classe mista. Defina os produtos locais

    P(u)=prod_i sum_{j=0}^{e_i} (-1)^j exp(iu(e_i-2j)a_i),
    C(u)=prod_i sum_{j=0}^{e_i} exp(iu(e_i-2j)a_i).

Ambos são reais: para P, fatores de e ímpar são puramente imaginários, em número par, e fatores de e par são reais; para C cada fator é real por simetria. P(u)=O_t(u²) em zero; C(0)=tau(t). A identidade de |x| da 124 e a diferenciação da 127 dão

    A^0/L=-(1/pi) integral_0^T [phi(s)-(s/2)phi'(s)] P(u) du/u²,
    G/L=(1/(2pi)) integral_0^T [-s phi'(s)] C(u) du/u²,
    s=u/T.                                               (2)

Para a segunda fórmula, h^+-h^-=-T d h^+/dT; derive a representação de h^+ = x/2 + (1/pi) integral_0^infinito [1-phi(u/T) cos(ux)]du/u². A derivada sob integral é legítima: phi'(0)=0, phi é C², phi(1)=phi'(1)=0, o integrando derivado é limitado perto de zero e de suporte compacto local em T. O sinal é -s phi', não +s phi'. O quociente é regular em zero (limite -phi''(0)/T²). Para t livre de quadrados de r=2m fatores, P=(-1)^m 2^r prod sin(u a_i), C=2^r prod cos(u a_i). Os dois multiplicadores são não negativos pela monotonicidade de phi da 127, mas o produto de cossenos NÃO tem sinal fixo em u. G>=0 decorre da identidade física, não de suposta positividade da fase. (2) fornece dois produtos de banda T, sem resíduo nem hipótese de cardinalidade central.

## 2. Largura pontual, inclusive repetidos

Fixe c>0, D qualquer subconjunto dos t pares com P^-(t)>n^c, incluindo qualquer máscara adaptativa Q. Por K(y)<<_k (1+y)^-2k,

    g(x)<<_k T^-1(1+T|x|)^-(2k-2).

Cada divisor é um par ORDENADO (d,t/d) na incidência da 124 eq.(2), cuja contagem relaxava justamente liberdade de quadrados e paridade. Logo a prova da 124 sec.4, sem alteração de nível, dá

    (1/H) sum_{t in D} W(t)(A^up-A^lo)
          <<_{c,k} T^-2 + n^(-.18)/T                     (3)

para T>=1. Para a faixa |x_d|>.01, use a contagem total O_c(H/L): crivo unidimensional para t e tau(t)<=2^Omega(t)<=2^(3/c). Não é necessário descartar repetidos para (3). A estimativa é de largura, portanto controla os dois erros unilaterais sem cancelamento. Escolher T fixo grande permite perda arbitrariamente pequena, mas NÃO demonstra que a integral da majorante seja <2H. Não afirmamos (3) para a rugosidade apenas logarítmica do primorial sem as reduções anteriores.

## 3. Obstrução para qualquer mistura convexa, uniforme na escolha escalar

Fixe k>=2. No setor C6 da 125 (n^.09<p<=n), seja A^alpha=alpha A^++(1-alpha)A^-, 0<=alpha<=1, o MESMO alpha para todos os t do bloco; pode variar com N,T. Para ambos os sinais separadamente,

    sum_{N<=n<2N} sum_{t in C6(n)} W(t)[±(A^alpha-A)]_+
           asymp_k N²/T²,  T0(k)<=T<=sqrt(log N).        (4)

A parte superior segue do envelope absoluto 124/126 para os dois extremos (127) e convexidade. Para o limite inferior, o erro por dobradiça é T^-1 F_alpha(s), F_alpha(s)=alpha B(s)+(1-alpha)s B'(s). Para alpha>0, F_alpha(0)>0; para alpha=0, F_0(1)<0 porque K tem cauda positiva. Por continuidade em alpha,s, cada alpha possui intervalo compacto não degenerado I contido em (0,infinito) no qual |F_alpha| tem cota inferior positiva e sinal constante. A mesma condição, com metade da margem, vale numa vizinhança de alpha. Por compacidade de [0,1], há FINITOS intervalos I_j e uma margem uniforme epsilon>0 tais que para todo alpha algum I_j tem |F_alpha|>=epsilon e sinal constante. Todos os intervalos têm largura positiva e extremos limitados.

Use as duas configurações da 125: (31,69,11,12,13,64)/100, S={0,1}; (11,20,69,13,22,65)/100, S={0,1,2}. Soma 2, S e complemento somam 1; os demais x_U estão separados de zero por margem fixa. Em vizinhança pequena permanecem separados por .02. As duas configurações têm cardinalidades centrais de paridades OPOSTAS. Se T|x_S| pertence a I_j, então

    (A^alpha-A)/L=(2/T)(-1)^|S| F_alpha(T|x_S|)
                           + O_k(T^(-(2k-1))).

O erro vem dos outros 62 termos, e T0(k) absorve-o uniformemente. Assim há magnitude >=epsilon L/T e sinais opostos para as duas configurações, mesmo se F_alpha for negativo.

Para contar produtos reais, repita 125 sec.3 com uma mudança NECESSÁRIA: dado o centro s_j>0 do intervalo I_j, desloque o centro móvel de b_0=log p_0/log N de 1-sum_{i in S,i!=0} b_i para 1-sum b_i + s_j/(2T). Tome raio r_j/T, com r_j suficientemente pequeno (por exemplo < largura(I_j)/16). Os quatro primos de índices 1..4 continuam em bandas fixas disjuntas; o último primo é escolhido em (N²/m,4N²/m), m=prod dos cinco anteriores. Então T x_S=-s_j+O(2r_j+T/log N), pois log t=2log N+O(1), log n=log N+O(1). Para N grande T<=sqrt(log N) implica T|x_S| in I_j. A separação das outras partições, rugosidade e disjunção das bandas preservam-se aumentando T0. Mertens ponderado (derivado de fatoriais na 125, sem usar a gralha de denominador na eq.1.4 original de Selberg) dá massa recíproca >>_j 1/T na banda móvel; TNP em intervalo de razão 4 dá >> N²/(m log N) escolhas do último. Portanto >>_k N²/(T log N) produtos distintos para cada configuração; uniformidade em alpha decorre da família finita.

Para W, aplique 125 eq.(4) com faixa |x_S|<=max_j sup I_j/T, e T0 grande para esta faixa <=.01. As duas bordas físicas de espessura rho H em cada janela contêm no bloco O_k(rho N²/(T log N)+rho N/(log N)^2+N^1.81) testemunhas. Escolha rho>0 fixo suficientemente pequeno e depois N grande, como na 125. Uma fração fixa dos produtos tem W>=30rho²(1-rho)²; multiplique por epsilon log N/T. Isso demonstra (4) para cada sinal, com constantes independentes de alpha. Vale para máscaras que não excluam primos >n^.09. É uma obstrução à melhora unilateral global por escolha de um ESCALAR de mistura, não exclui cancelamento líquido na média da 127 (hipótese de regularidade 6 ainda aberta), pesos dependentes dos divisores, ou outras famílias. O bracket (1) contorna a obstrução com seleção por paridade, e sua largura quadrática é afiada em média no mesmo setor porque contém A^alpha e A.

## 4. Fontes e execução

Fonte primária Selberg, An Elementary Proof of the Prime-Number Theorem, Annals 50 (1949), p.305 eq.(1.1), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf (imagem da página conferida; eq.1.4 tem denominador impresso x, não usado). Contexto de majorantes/minorantes: Carneiro e Littmann, Entire approximations for a class of truncated and odd functions, https://arxiv.org/abs/1309.1527 , introdução e Teorema 2 consultados. Não se atribuem as novas deduções a estes autores; as entradas de crivo/incidência das 124–125 ainda não têm revisão independente.

Código global_parity_spectral_bracket_test.js executado em V8. Primeira versão falhou em comparação numérica por atribuir zero ao integrando de P/u² em u=0 quando há exatamente dois expoentes ímpares. O limite correto é -prod_{e_i impar}(e_i+1)a_i neste caso; se há >=4, é zero. A segunda execução corrigida passou; a terceira, abaixo, acrescenta a geometria e teste de dominância para 21 valores de alpha. As quadraturas com k=2 usam B(0)=6 log(2)/pi, pois integral_0^infinito sin^4(x)/x³ dx=log 2 (duas integrações por partes e integral de Frullani oscilatória). Os exemplos físicos são inteiros das janelas n=64,128,256,512, fatorados por divisão de teste, não amostra aleatória. As fases, integrais, e margens da mistura usam ponto flutuante; as máscaras geométricas usam inteiros exatos representáveis em JS. Os testes não certificam assíntotas nem constantes de crivo.

Saída da execução final:
```json
{
  "vectors": 126,
  "physical": 72,
  "repeated": 52,
  "phaseChecks": 1008,
  "comparisons": 378,
  "divisors": 3568,
  "maxError": 1.892020762284119e-9,
  "minGap": 0.0017161130201256702,
  "geometry": 2688,
  "mixChecks": 42,
  "minDominance": 0.5438013453433469
}
```

Decisão: não investir em misturas escalares visando erro unilateral o(T^-2) na região mista. Passar a estimar o par de somas espectrais P,C ou a regularidade assinada da 127. O bracket global é utilizável como certificado unilateral, mas não houve melhora no orçamento R_Q de quadrados próprios, na ordem absoluta do erro, nem controle de E_Q/H<2, certificação Lean ou revisão independente. Legendre e RH permanecem abertos. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
