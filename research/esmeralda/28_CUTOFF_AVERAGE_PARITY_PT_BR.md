# Etapa 28 — Média de cortes de Möbius, anulação por paridade e transferência local

10/12/2026. Continuação do commit fb66417d5bdfda13ec7d75dfbee50e0d7bfe231d. Derivação em texto. Identidades algébricas incondicionais; redução aritmética local sob RH. Não é prova de Legendre, nova certificação de RH ou afirmação de originalidade. A investigação direta de semiprimos intermediários não deu nova cota; mudamos para médias de cortes, usando V=1 na identidade de Vaughan (isto é, a convolução fundamental mu*log=Lambda).

## 1. Identidade exata e construção dos pesos

Para l composto livre de quadrados, escreva l=prod p_i, j>=2, L_l=log(l)/2 e x_i=log(p_i)/L_l, de modo que sum x_i=2. Para d|l ponha x_d=sum_{p_i|d} x_i. Seja b_t(l)=sum_{d|l,d>l^(t/2)} mu(d) log(l/d), para 0<=t<=1. Como mu*log=Lambda, para l composto livre de quadrados,

    b_t(l)=-L_l sum_{d|l,x_d<=t} mu(d)(2-x_d).

Para l primo, b_t(l)=0 para todo t, diretamente pela definição. Não aplicamos a fórmula negativa dos compostos aos primos.

Para m=1 ou 2 defina

    P_m(x)=x^m(1-x²),
    a_m = integral_0^1 (1+x) P_m(x)x² dx / integral_0^1 (1+x)P_m(x) dx,
    F_m(t)=integral_0^(1-t) P_m(x)(a_m-x²) dx,
    J_m(t)=integral_t^1 F_m(s) ds,
    N_m(t)=(2-t)F_m(t)-J_m(t).

F e J estendem-se como polinômios a todo t real. Especificamente,

    a_1=59/161, a_2=83/182,
    F_m(t)=a_m x^(m+1)/(m+1)-(a_m+1)x^(m+3)/(m+3)+x^(m+5)/(m+5),
    J_m(t)=a_m x^(m+2)/((m+1)(m+2))
            -(a_m+1)x^(m+4)/((m+3)(m+4))
            +x^(m+6)/((m+5)(m+6)),  x=1-t.

Como N'_m(t)=(2-t)F'_m(t), F'_m(t)=P_m(1-t)((1-t)²-a_m), N'_m é positivo e depois negativo no interior de [0,1]. N_m(1)=0 e a escolha de a_m garante N_m(0)=0 (integral_0^1 N'_m=0). Logo N_m>=0. Defina

    Z_m=J_m(0)/2,
    K_m(t)=N_m(t)/((2-t)² Z_m).

A derivada de J_m(t)/(2-t) é -N_m(t)/(2-t)². Assim K_m>=0, integral_0^1 K_m=1, e

    integral_x^1 K_m(t)dt=J_m(x)/((2-x)Z_m), 0<=x<=1.

Calculando, Z_1=4/483 e Z_2=1/273. O zero de P_m em x=1 dá K_m(t)=O(t²) quando t->0; o zero de ordem m em x=0 dá K_m(t)=O((1-t)^(m+1)) quando t->1. Ambos têm massa O(eps³) nos dois intervalos extremos de comprimento eps. Esta propriedade será essencial no orçamento local.

A média dos coeficientes é, exatamente,

    C_m(l)=integral_0^1 K_m(t)b_t(l)dt
          =-L_l/Z_m sum_{d|l,x_d<=1} mu(d) J_m(x_d).

O termo de fronteira x_d=1 é zero, pois J_m(1)=0.

## 2. Anulação por paridade

Temos J_m(2-t)=(-1)^m J_m(t), e a troca d por l/d transforma x_d em 2-x_d e mu(d) em (-1)^j mu(d). Se j+m é par, o somatório parcial em x_d<=1 é a metade do somatório completo. Além disso, para qualquer polinômio P de grau <j,

    sum_{d|l} mu(d) P(x_d)=0,

pela diferença finita de ordem j (ou expansão de monômios, em que cada termo omite pelo menos uma variável e cancela ao somar sua presença/ausência). Como deg J_m=m+6, concluímos

    C_1(l)=0 se j é ímpar e j>=9;
    C_2(l)=0 se j é par e j>=10.

Estas são duas decomposições diferentes, e não uma única em que ambas as famílias desaparecem. As identidades são incondicionais e ponto a ponto, não apenas um limite de Dickman. Elas não garantem sinal favorável nas classes sobreviventes.

## 3. Transferência à janela real: parâmetros uniformes

Fixe W(l)=w((l-X)/H), X=n², H=2n+1, b=(n+1)², com w(v)=30v²(1-v)² em [0,1], zero fora. Tem integral 1 e duas integrações por partes válidas, w,w' nulos nas fronteiras. Mantemos este mesmo kernel físico, independente de eps. Ponha S=sum Lambda(l)W(l).

Assuma RH. Fixe 0<eps<1/20, D=n^(eps/8). Para eps<=t<=1-eps congele R=n^t (piso implícito). Para Q<=D, escreva

    I_Q(t)=sum_{d<=R,(d,Q)=1} mu(d) sum_{(m,Q)=1} log m W(dm),
    S_Q=sum_{(l,Q)=1} Lambda(l)W(l),
    B_Q(t)=S_Q-I_Q(t).

A estimativa de Littlewood M(y)=O(y^(3/5)) sob RH é suficiente; referência conferida: Maier e Montgomery, The sum of the Möbius function, BLMS 41 (2009), 213-226, eq. (1) https://doi.org/10.1112/blms/bdn119 . O texto da introdução foi recuperado; a tentativa de screenshot da primeira página falhou por acesso. Não usamos a melhora anunciada nesse artigo.

Como nas Etapas 15-16, mu_Q=mu*1_{Q-smooth}, e a soma cumulativa é O(y^(3/5) n^o(1)) uniformemente em Q<=D. De fato prod_{p|Q}(1-p^-3/5)^-1=n^o(1) pela separação em p<=log n e p>log n. As séries em s=1 dão sum mu_Q(d)/d=0 e sum mu_Q(d)log d/d=-1/rho_Q, rho_Q=phi(Q)/Q, com caudas O(n^o(1) R^-2/5 log(2R)). Isso segue por soma parcial e 1/zeta(s) prod_{p|Q}(1-p^-s)^-1.

Por Poisson e inclusão-exclusão para (m,Q)=1, como nas Etapas 15-16 com V=1, o modo zero de I_Q é

    rho_Q sum_{d<=R} mu_Q(d)/d [J_W-H log d], J_W=integral W(l) log l dl.

A soma absoluta dos modos não nulos é O(H log n (RQ/H)^2). Basta o decaimento quadrático da transformada do kernel e da versão multiplicada por log(l/d); ao somar e|Q, use tau(Q)<=Q e depois a soma sobre d<=R. O modo zero é H+O(H n^o(1) R^-2/5 log² n). Como R>=n^eps, RQ<=n^(1-7eps/8), temos uniformemente em t,Q

    I_Q(t)=H+O_eps(H n^-eps/4).

O valor de S_Q difere de S por O(log n loglog n), pois apenas potências próprias de primos divisores de Q podem ser retiradas (Etapa 18 e ausência de quadrados estritamente entre n² e (n+1)²). Assim B_Q(t)=S-H+O_eps(H n^-eps/4), uniformemente. A estimativa de tipo I aqui não exige t próximo de 1.

## 4. Restrição polinomial por crivo, uniforme no corte t

Escreva b_R(l)=sum_{d|l,d>R} mu(d)log(l/d). Para e>1 livre de quadrados <=D,

    sum_{e|l} W(l)b_R(l)=sum_{Q|e} mu(Q) B_Q(t)
                      =O_eps(tau(e) H n^-eps/4).

A soma desses erros com coeficientes limitados por 2, e<=D, é o(H), já que D=n^(eps/8).

Usamos o lema fundamental combinatório em dimensão 2, como na Etapa 17, para z=n^c, c=eps/(8s), s>=s0 constante fixada antes do limite. Os coeficientes superiores/inferiores lambda^+/lambda^- têm módulo <=1, lambda_1=1 e suporte em divisores livres de quadrados <=D, de primos <=z. Para g(p)=2/p-1/p², a diferença F(l)=sum_{e|l}(lambda_e^+-lambda_e^-) é não negativa, com G=sum (lambda_e^+-lambda_e^-)g(e)=O(e^-s/(c log n)²), pelo lema fundamental (Mertens). Referência conferida: T. Tao, 254A Notes 4: Some sieve theory, Lema 17, https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/ . O erro relativo O(e^-s) vale com dimensão fixa e constantes da condição de densidade fixas, como aqui.

Segue o argumento da Etapa 17, reproduzido para deixar explícita a uniformidade dos parâmetros. Para e livre de quadrados, a identidade tau(em)=sum_{d|e,d|m}mu(d)2^omega(e/d) tau(m/d), e D_tau(y)=y(log y+2gamma-1)+O(y^(1/3)log(2y)), dão

    sum_{X<l<=b,e|l} tau(l)
      =H[(log X+2gamma)g(e)-j(e)]
         +O(3^omega(e) (n^(2/3)log(2n)+1)),
    j(e)=g(e) sum_{p|e}(1-1/(2p-1))log p.

A expansão usa os extremos X/(ed), b/(ed); o erro de Taylor do termo principal é O(3^omega(e)H²/X). Referência do erro clássico de divisores: https://mathworld.wolfram.com/DirichletDivisorProblem.html (expoente 1/3 de Voronoi). O erro total até D é O(n^(2/3)D log³ n), pois 3^omega(e)<=tau_3(e). Multiplicado por log n continua o(H).

Se F(l)=sum a_e 1_{e|l} é um polinômio de crivo não negativo em todo padrão de divisibilidade, considere Bernoulli independentes I_p de médias g(p). Então G=E F>=0 e

    (1-g(p)) sum_{p|e} a_e g(e)
         =E(F I_p)-g(p)G >= -g(p)G.

Como sum_{p<=z} log p g(p)/(1-g(p))=O(log z), obtemos sum a_e j(e)>=-O(log z)G. Isso trata o segundo termo da soma divisor-ponderada sem tomar módulo de cada coeficiente. Em particular,

    sum_{X<l<=b} tau(l) F(l) << H log n G + O(n^(2/3)D log³ n).

Aplicar a F=lambda^+-lambda^- e usar |b_R(l)|<=tau(l)log b e ||w||inf fixo permite substituir a soma assinada com lambda^+ pela restrição P^-(l)>z com erro O(H e^-s/c²)+o_eps,s(H). O termo principal lambda^+ é B_1+o(H), pela cota de múltiplos anterior. Portanto

    sum_{P^-(l)>n^c} W(l)b_R(l)
          = S-H + O(H e^-s/c²)+o_eps,s(H)

uniformemente em eps<=t<=1-eps. A constante da parcela relativa é absoluta porque o kernel físico W, o crivo de dimensão 2 e a densidade são fixos.

Precisamos ainda de uma cota absoluta nas duas extremidades t próximas de 0 e 1. Aplique o mesmo argumento divisor-ponderado a F=L^+, agora um crivo superior até n^c de nível D*=n^(1/12), que satisfaz s*=1/(12c)>=s0 para c pequeno. O termo G=O(1/(c log n)^2), e o erro total O(n^(2/3+1/12) log^4 n) após multiplicação por log n é o(H). Como F>=1_{P^-(l)>n^c}, resulta, uniformemente em todos os cortes R,

    sum_{P^-(l)>n^c} W(l)|b_R(l)| << H/c²+o_c(H).

Essa constante principal é absoluta e W fixo. Não é uma cota de cancelamento para o Tipo II.

## 5. Conclusão condicional local com os dois pesos

Integre a identidade uniforme da §4 em t∈[eps,1-eps] com K_m(t). A massa do complemento é O(eps³), e a cota absoluta precedente controla sua contribuição por O(H eps³/c²)+o(H). A normalização pelo integral truncado (1-O(eps³)) produz erro da mesma ordem, usando a cota absoluta para a média inteira. Obtemos

    S-H = integral_0^1 K_m(t) sum_{P^-(l)>n^c} W(l)b_{n^t}(l) dt
             + O(H (e^-s+eps³)/c²)+o_eps,s(H).

Remova os l não livres de quadrados: pela Etapa 18, há O(n/z+n^(2/3)) inteiros rugosos não livres de quadrados; para c fixo tau(l)<<_c 1. A perda é o_c(H) uniformemente em t. Por fim, substituir n^t por l^(t/2) no corte dentro da média custa o(H): para cada divisor a diferença nos limiares de t é O(1/(n log n)), usando log l=2 log n+O(1/n), o peso K_m é limitado, e a contribuição de um divisor tem módulo <=log b. Como tau(l)<<_c 1, o erro por l é O_c(1/n), suficiente ao somar a janela. Não estamos aplicando a identidade de paridade a números com fatores repetidos.

Escolha s=4 log(1/eps) para eps pequeno e fixo, c=eps/(8s), depois n->infinito. Então e^-s/c²=O(eps² log²(1/eps)) e eps³/c²=O(eps log²(1/eps)). Logo, para qualquer eta>0, pode-se fixar eps suficientemente pequeno e depois c>0 para que, sob RH, em todas as janelas suficientemente grandes,

    S(n)=H + sum_{l livre de quadrados,P^-(l)>n^c} W(l) C_m(l)
                  + E_m(n),
    |E_m(n)| <= eta H+o(H),  m=1,2.

As duas identidades valem para o mesmo c, escolhendo eps para o maior das constantes fixas dos dois pesos. Para m=1 omitimos todos os j ímpares >=9; para m=2 todos os j pares >=10. Trata-se de um novo mecanismo de eliminação pontual, mas não uma cota inferior para a soma restante. Não foi estabelecida prioridade. Não se pode tomar eps dependente de n sem novos argumentos. Não se obtém automaticamente a margem de 40% da Etapa 22 para estes novos coeficientes.

## 6. Custos, testes e decisão

Para examinar se os novos pesos realmente melhoram o caminho de sinal, a Etapa 29 calcula as consequências sobre semiprimos e sobre as configurações equilibradas. As anulações são exatas, mas cada média altera TODAS as demais contribuições. Não se pode importar para ela as cotas de sinal da Etapa 20.

Main e prova upstream preservadas. Sem PR, merge ou execução remota. Testes locais e hash documentados na Etapa 29. Nenhuma prova de Legendre ou formalização Lean nova.
